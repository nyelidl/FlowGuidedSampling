"""Target-specific TA-M2 schedule and checkpoint-compatible optimization."""
import copy
import hashlib
import json
import math
import random
from pathlib import Path
import time

import numpy as np
import torch

from ._batch import make_batch
from ._chunk_bank import digest
from ._loss import atomic_loss
from ._model import Network, read_checkpoint
from ._prior import AccessibleMultiScalePrior
from .jacobian import atomic_velocity, forcefm_jacobian
from .preparation import graph_path, read_rows, seed_all
from .training import save_state, write_csv

COUNTS={'near_native':600,'local':1050,'intermediate':900,'entrance':450}


def sample(graph, values, i):
    g=copy.deepcopy(graph)
    g['ligand'].pos=torch.from_numpy(values['positions_A'][i].copy())
    g.u_tr=torch.from_numpy(values['u_tr'][i].copy()).reshape(1,3)
    g.u_rot=torch.from_numpy(values['u_rot'][i].copy()).reshape(1,3)
    g.u_tor=torch.from_numpy(values['u_tor'][i].copy())
    g.num_torsions=torch.tensor([len(g.u_tor)],dtype=torch.long)
    edges=g['ligand','ligand'].edge_index.T[g['ligand'].edge_mask]
    masks=g['ligand'].mask_rotate
    jac=forcefm_jacobian(g['ligand'].pos,edges,masks if isinstance(masks,np.ndarray) else masks[0])
    target=atomic_velocity(jac,g.u_tr[0],g.u_rot[0],g.u_tor)
    np.testing.assert_allclose(target.numpy(),values['u_atomic'][i],atol=2e-5)
    return g,float(values['time'][i]),jac


def freeze_stream(rows, ident, graphs, paths, eval_file, seed, count):
    index=[r['id'] for r in rows].index(ident)
    with np.load(eval_file) as data:
        holdout={np.round(x,3).astype('float32').tobytes() for x in data['initial_positions_A']}
    labels=[(category,kind) for category,n in COUNTS.items()
            for kind in ('time_zero','continuous') for _ in range(n//2)]
    rng=np.random.default_rng(int(hashlib.sha256(f'schedule-{seed}-{ident}'.encode()).hexdigest()[:16],16))
    rng.shuffle(labels)
    prior=AccessibleMultiScalePrior(rows, graphs, paths)
    samples=[]
    pools={}
    for slot,(category,kind) in enumerate(labels[:count]):
        derived=int(hashlib.sha256(f'TA-train-{seed}-{ident}-{slot}'.encode()).hexdigest()[:8],16)
        seed_all(derived)
        for attempt in range(1,501):
            data=prior.propose(index,category,time=0. if kind=='time_zero' else None)
            if data is None:
                continue
            g,diag=data
            x=g['ligand'].pos.numpy().astype('float32')
            if np.round(x,3).tobytes() in holdout:
                continue
            edges=g['ligand','ligand'].edge_index.T[g['ligand'].edge_mask]
            masks=g['ligand'].mask_rotate
            jac=forcefm_jacobian(g['ligand'].pos,edges,masks if isinstance(masks,np.ndarray) else masks[0])
            row=dict(positions_A=x,u_tr=g.u_tr.numpy().reshape(3),u_rot=g.u_rot.numpy().reshape(3),
                     u_tor=g.u_tor.numpy(),u_atomic=atomic_velocity(jac,g.u_tr[0],g.u_rot[0],g.u_tor).numpy(),
                     time=diag['flow_time'],category=category,sample_type=kind,proposals=attempt,replayed=0)
            break
        else:
            pool=pools.get((category,kind),[])
            if not pool:
                raise RuntimeError(f'{ident}: exhausted {category}/{kind} slot {slot} without acceptable replay')
            row=dict(pool[(slot+derived)%len(pool)],proposals=attempt,replayed=1)
        samples.append(row)
        pools.setdefault((category,kind),[]).append(row)
    return {k:np.stack([r[k] for r in samples]) for k in samples[0]}


def finetune(cfg):
    rows=read_rows(cfg['manifest'])
    ident=cfg['system']
    seed=int(cfg.get('seed',42))
    count=int(cfg.get('exposures',3000))
    batch_size=int(cfg.get('batch_size',2))
    if not 1<=count<=3000 or batch_size<1 or count%batch_size:
        raise ValueError('Expected 1–3000 exposures divisible by batch size')
    out=Path(cfg['output']);out.mkdir(parents=True,exist_ok=True)
    if (out/'latest.pt').exists():
        raise FileExistsError('Set a new output for a separate adaptation run')
    device=torch.device(cfg.get('device','cuda'))
    checkpoint=Path(cfg['checkpoint'])
    stream=Path(cfg['stream']) if cfg.get('stream') else out/'training_stream.npz'
    eval_file=Path(cfg['evaluation_bank'])
    if stream.exists():
        with np.load(stream) as data:
            samples={k:data[k] for k in data.files}
    else:
        if cfg.get('stream'):
            raise FileNotFoundError(stream)
        samples=freeze_stream(rows,ident,cfg['graphs'],cfg['paths'],eval_file,seed,count)
        np.savez_compressed(stream,**samples)
    if len(samples['time'])<count:
        raise ValueError('Training stream has fewer exposures than requested')
    with np.load(eval_file) as data:
        held_out={np.round(x,3).astype('float32').tobytes() for x in data['initial_positions_A']}
    if any(np.round(x,3).astype('float32').tobytes() in held_out for x in samples['positions_A'][:count]):
        raise ValueError('Held-out pose occurs in the adaptation stream')
    seed_all(seed)
    module=Network(float(cfg.get('ema_decay',.999))).to(device)
    state=read_checkpoint(checkpoint)
    ema={key.removeprefix('module.'):val for key,val in state['ema'].items() if key.startswith('module.')}
    module.model.load_state_dict(ema)
    module.ema.module.load_state_dict(ema)
    module.ema.n_averaged.zero_()
    del state,ema
    graph=torch.load(graph_path(cfg['graphs'],ident),map_location='cpu',weights_only=False)
    if 'orig_pos' in graph['ligand']:del graph['ligand'].orig_pos
    if 'rmsd_matching' in graph:del graph.rmsd_matching
    opt=torch.optim.AdamW(module.model.parameters(),lr=float(cfg.get('learning_rate',.0005)),
                         weight_decay=float(cfg.get('weight_decay',.0001)))
    updates=count//batch_size
    warmup=int(cfg.get('warmup_updates',50))
    def factor(step):
        if step<warmup:
            return max(.001,(step+1)/warmup)
        return .5*(1+math.cos(math.pi*min(1.,(step-warmup)/max(1,updates-warmup))))
    scheduler=torch.optim.lr_scheduler.LambdaLR(opt,lr_lambda=factor)
    history=[]
    milestones=set(cfg.get('checkpoint_exposures',[100,500,1000,2000,3000]))|{count}
    start=time.perf_counter()
    for i in range(updates):
        module.model.train()
        batch,jacs=make_batch([sample(graph,samples,k) for k in range(i*batch_size,(i+1)*batch_size)],device)
        opt.zero_grad(set_to_none=True)
        loss=atomic_loss(*module.model(batch),batch,jacs)[0]
        if not torch.isfinite(loss):
            raise FloatingPointError('Nonfinite adaptation loss')
        loss.backward()
        grad=torch.nn.utils.clip_grad_norm_(module.model.parameters(),float(cfg.get('gradient_clip',.5)))
        if not torch.isfinite(grad):
            raise FloatingPointError('Nonfinite adaptation gradient')
        opt.step()
        module.ema.update_parameters(module.model)
        scheduler.step()
        seen=(i+1)*batch_size
        history.append(dict(exposures=seen,updates=i+1,atomic_velocity_mse=float(loss.detach()),
                            gradient_norm_before_clip=float(grad),learning_rate=opt.param_groups[0]['lr'],
                            elapsed_seconds=time.perf_counter()-start))
        if seen in milestones:
            run={'id':ident,'method':'FT-M2','seed':seed,'stream_sha256':digest(stream),
                 'evaluation_bank_sha256':digest(eval_file),'pretrained_checkpoint_sha256':digest(checkpoint),
                 'weights_for_primary_comparison':'raw'}
            payload=dict(run=run,exposures=seen,updates=i+1,model=module.model.state_dict(),
                         ema=module.ema.state_dict(),optimizer=opt.state_dict(),scheduler=scheduler.state_dict(),
                         history=history,torch_rng=torch.get_rng_state(),
                         cuda_rng=torch.cuda.get_rng_state_all() if device.type=='cuda' else [],
                         numpy_rng=np.random.get_state(),python_rng=random.getstate())
            target=out/f'exposure_{seen:04d}.pt'
            save_state(target,payload)
            latest=out/'latest.pt'
            latest.unlink(missing_ok=True)
            latest.hardlink_to(target)
            write_csv(out/'training.csv',history)
    (out/'stream_provenance.json').write_text(json.dumps(run,indent=2)+'\n')
    return out/'latest.pt'
