"""Train unchanged M2-F ForceFM on accepted chunks from frozen HiQBind training systems."""
from __future__ import annotations

import csv
import hashlib
import json
import math
import random
import time
from pathlib import Path

import numpy as np
import torch
import yaml
from ._chunk_bank import ChunkBank, digest
from ._batch import make_batch
from ._loss import atomic_loss
from .jacobian import forcefm_jacobian, atomic_velocity
from ._model import Network

def count_parameters(model):
    return sum(p.numel() for p in model.parameters())


def model_hash(model):
    block=hashlib.sha256()
    for key,value in model.state_dict().items():
        block.update(key.encode());block.update(value.detach().cpu().contiguous().numpy().tobytes())
    return block.hexdigest()


def ready(bank,ident,epoch):
    graph,t,edges,masks,atomic,category,kind=bank.sample(ident,epoch)
    jac=forcefm_jacobian(graph['ligand'].pos,edges,masks)
    actual=atomic_velocity(jac,graph.u_tr[0],graph.u_rot[0],graph.u_tor)
    np.testing.assert_allclose(actual.numpy(),atomic,atol=2e-5)
    return (graph,t,jac),category,kind


def atomic_diagnostics(pred,batch,jacs,kinds,categories):
    tr,rot,tor=pred;offset=0;rows=[]
    for i,(kind,category,jac,n) in enumerate(zip(kinds,categories,jacs,batch.num_torsions)):
        n=int(n)
        velocity=atomic_velocity(jac,tr[i],rot[i],tor[offset:offset+n]).detach()
        target=atomic_velocity(jac,batch.u_tr[i],batch.u_rot[i],
                               batch.u_tor[offset:offset+n]).detach()
        error=velocity-target
        pnorm=float(velocity.norm());tnorm=float(target.norm())
        rows.append({'sample_type':kind,'category':category,
                     'atomic_rmse':float(error.square().sum(1).mean().sqrt()),
                     'atomic_cosine':float((velocity*target).sum()/(pnorm*tnorm))
                          if pnorm>1e-8 and tnorm>1e-8 else float('nan'),
                     'magnitude_ratio':pnorm/tnorm if tnorm>1e-8 else float('nan'),
                     'predicted_atomic_rms':float(velocity.square().sum(1).mean().sqrt()),
                     'target_atomic_rms':float(target.square().sum(1).mean().sqrt()),
                     'translation_error':float((tr[i]-batch.u_tr[i]).norm().detach()),
                     'rotation_error':float((rot[i]-batch.u_rot[i]).norm().detach()),
                     'torsion_error':float((tor[offset:offset+n]-batch.u_tor[offset:offset+n])
                          .square().mean().sqrt().detach()) if n else 0.0})
        offset+=n
    return rows


def save_state(path,state):
    path.parent.mkdir(parents=True,exist_ok=True)
    temp=path.with_suffix('.tmp.pt')
    torch.save(state,temp);temp.replace(path)


def train(config, manifest, graphs, poses, out, *, resume=False, device='cuda',
          validation=None):
    """Run the production scratch-training loop against frozen accepted chunks."""
    run_root=Path(out)
    run_root.mkdir(parents=True,exist_ok=True)
    manifest=Path(manifest)
    config=Path(config)
    settings=yaml.safe_load(config.read_text());train=settings['training']
    if train['precision'] not in ('fp32','bf16'):
        raise ValueError('Expected fp32 or bf16')
    epochs=int(train['epochs'])
    device=torch.device(device)
    cuda=device.type=='cuda'
    seed=int(settings['seed']);random.seed(seed);np.random.seed(seed);torch.manual_seed(seed)
    torch.cuda.manual_seed_all(seed);torch.set_num_threads(2)
    torch.set_float32_matmul_precision('highest')
    bank=ChunkBank(manifest,graphs,poses)
    bank.load_graphs()
    physical=int(train['physical_batch_size']);accum=int(train['gradient_accumulation_steps'])
    effective=physical*accum
    if effective<1:raise ValueError('Invalid batch configuration')
    groups_per_epoch=math.ceil(len(bank.ids)/effective)
    planned_updates=groups_per_epoch*int(train['epochs'])
    warmup=int(train['warmup_updates'])
    module=Network(float(train['ema_decay'])).to(device)
    model=module.model
    if count_parameters(model)!=36023298:
        raise ValueError(f'Changed network parameter count: {count_parameters(model)}')
    initial_hash=model_hash(model)
    optimizer=torch.optim.AdamW(model.parameters(),lr=float(train['learning_rate']),
                                weight_decay=float(train['weight_decay']))
    def factor(step):
        if step<warmup:return max(1e-4,(step+1)/max(1,warmup))
        phase=min(1.,(step-warmup)/max(1,planned_updates-warmup))
        return 0.5*(1+math.cos(math.pi*phase))
    scheduler=torch.optim.lr_scheduler.LambdaLR(optimizer,lr_lambda=factor)
    out=run_root/'checkpoints'
    out.mkdir(exist_ok=True)
    run_config={'source_model':'ForceFM Base_FM_Model','parameters':36023298,
                'initial_model_sha256':initial_hash,'config_sha256':digest(config),
                'effective_manifest_sha256':digest(manifest),
                'seed':seed,'physical_batch':physical,'effective_batch':effective,
                'epochs':int(train['epochs']),'planned_updates':planned_updates,
                'warmup_updates':warmup,'loss':'atomic_velocity_MSE',
                'sigma_scaling':False,'precision':train['precision'],
                'validation_or_test_training_input':False}
    config_file=run_root/'frozen_run.json'
    if config_file.exists() and json.loads(config_file.read_text())!=run_config:
        raise ValueError('Frozen production configuration changed')
    config_file.write_text(json.dumps(run_config,indent=2)+'\n')
    epoch=0;cursor=0;updates=0;exposures=0;history=[];sample_history=[]
    latest=out/'periodic/latest.pt'
    if latest.exists():
        if not resume:raise FileExistsError(f'{latest}; pass --resume')
        state=torch.load(latest,map_location='cpu',weights_only=False)
        if state['run_config']!=run_config:raise ValueError('Checkpoint configuration mismatch')
        model.load_state_dict(state['model']);module.ema.load_state_dict(state['ema'])
        optimizer.load_state_dict(state['optimizer']);scheduler.load_state_dict(state['scheduler'])
        torch.set_rng_state(state['torch_rng']);torch.cuda.set_rng_state_all(state['cuda_rng']) if cuda else None
        np.random.set_state(state['numpy_rng']);random.setstate(state['python_rng'])
        epoch=state['epoch'];cursor=state['cursor'];updates=state['updates']
        exposures=state['exposures'];history=state['history']
        diagnostic_file=run_root/'logs/sample_diagnostics.csv'
        if diagnostic_file.exists():
            sample_history=list(csv.DictReader(diagnostic_file.open()))
    elif resume:
        raise FileNotFoundError(latest)
    start=time.time()
    for e in range(epoch,epochs):
        block_start=time.time()
        block=e//20
        if bank.block!=block:bank.load_block(block,wait=False)
        block_wait=time.time()-block_start
        order=bank.ids.copy();random.Random(seed+e*7919).shuffle(order)
        groups=[order[i:i+effective] for i in range(0,len(order),effective)]
        begin=cursor if e==epoch else 0
        epoch_losses=[];data_seconds=0.;compute_seconds=0.;optimizer_seconds=0.
        epoch_start=time.time()
        for group_index in range(begin,len(groups)):
            ids=groups[group_index]
            optimizer.zero_grad(set_to_none=True)
            metrics=[]
            for start_index in range(0,len(ids),physical):
                data_start=time.time()
                sub=ids[start_index:start_index+physical]
                samples=[ready(bank,ident,e) for ident in sub]
                batch,jacs=make_batch([item[0] for item in samples],device)
                data_seconds+=time.time()-data_start
                compute_start=time.time()
                model.train()
                with torch.autocast(device.type,dtype=torch.bfloat16,
                                    enabled=train['precision']=='bf16'):
                    prediction=model(batch)
                # Kinematic Jacobian and atomic velocity loss remain FP32.
                prediction=tuple(part.float() for part in prediction)
                loss=atomic_loss(*prediction,batch,jacs)[0]
                if not torch.isfinite(loss):
                    raise FloatingPointError(f'Nonfinite loss epoch {e+1} group {group_index}')
                weighted=loss*(len(sub)/len(ids))
                weighted.backward()
                compute_seconds+=time.time()-compute_start
                metrics.append(float(weighted.detach()))
                if updates%100==0:
                    rows=atomic_diagnostics(prediction,batch,jacs,
                        [item[2] for item in samples],[item[1] for item in samples])
                    for record in rows:
                        record.update({'epoch':e+1,'update':updates+1})
                    sample_history.extend(rows)
            optimizer_start=time.time()
            preclip=float(torch.nn.utils.clip_grad_norm_(model.parameters(),
                          float(train['gradient_clip'])))
            if not math.isfinite(preclip):
                raise FloatingPointError(f'Nonfinite gradient epoch {e+1} group {group_index}')
            optimizer.step();module.ema.update_parameters(model);scheduler.step()
            optimizer_seconds+=time.time()-optimizer_start
            updates+=1;exposures+=len(ids)
            epoch_losses.append(sum(metrics))
            if updates%int(train['checkpoint_updates'])==0 and group_index+1<len(groups):
                state=state_dict(module,optimizer,scheduler,run_config,e,group_index+1,
                                 updates,exposures,history)
                save_state(latest,state)
                save_state(out/f'periodic/update_{updates:07d}.pt',state)
                print('checkpoint update',updates,'exposures',exposures,flush=True)
        cursor=0
        validation_loss=(validation(module.ema.eval(),device,graphs) if validation is not None else None)
        history.append({'epoch':e+1,'updates':updates,'exposures':exposures,
                        'validation_atomic_MSE':validation_loss,
                        'mean_atomic_loss':float(np.mean(epoch_losses)) if epoch_losses else float('nan'),
                        'learning_rate':optimizer.param_groups[0]['lr'],
                        'block_wait_seconds':block_wait,
                        'data_seconds':data_seconds,'forward_backward_seconds':compute_seconds,
                        'optimizer_seconds':optimizer_seconds,
                        'epoch_seconds':time.time()-epoch_start,
                        'samples_per_second':len(bank.ids)/max(1e-9,time.time()-epoch_start),
                        'elapsed_seconds':time.time()-start,
                        'peak_gpu_memory_bytes':(torch.cuda.max_memory_allocated(device) if cuda else 0)})
        if (e+1)%5==0 or e==0:
            print('epoch',e+1,'updates',updates,'exposures',exposures,
                  'loss',round(history[-1]['mean_atomic_loss'],4),flush=True)
        # Commit one complete exposure to every eligible complex after each
        # epoch. A restart replays only an uncommitted partial epoch.
        state=state_dict(module,optimizer,scheduler,run_config,e+1,0,
                         updates,exposures,history)
        save_state(latest,state)
        if e+1 in train['milestone_epochs'] or updates%int(train['checkpoint_updates'])==0:
            save_state(out/f'periodic/epoch_{e+1:04d}.pt',state)
        write_csv(run_root/'logs/training.csv',history)
        if sample_history:write_csv(run_root/'logs/sample_diagnostics.csv',sample_history)
        (run_root/'logs/execution.json').write_text(json.dumps({
            'completed_epochs':e+1,'updates':updates,'accepted_exposures':exposures,
            'elapsed_seconds':time.time()-start,
            'gpu_name':(torch.cuda.get_device_name(device) if cuda else 'CPU'),
            'peak_allocated_gpu_bytes':(torch.cuda.max_memory_allocated(device) if cuda else 0),
            'peak_reserved_gpu_bytes':(torch.cuda.max_memory_reserved(device) if cuda else 0)},indent=2)+'\n')
    if epochs==int(train['epochs']):
        save_state(out/f'final/epoch_{epochs:04d}.pt',state_dict(module,optimizer,scheduler,
                   run_config,epochs,0,updates,exposures,history))


def state_dict(module,optimizer,scheduler,config,epoch,cursor,updates,exposures,history):
    return {'run_config':config,'epoch':epoch,'cursor':cursor,'updates':updates,
            'exposures':exposures,'model':module.model.state_dict(),
            'ema':module.ema.state_dict(),'optimizer':optimizer.state_dict(),
            'scheduler':scheduler.state_dict(),'history':history,
            'torch_rng':torch.get_rng_state(),'cuda_rng':torch.cuda.get_rng_state_all(),
            'numpy_rng':np.random.get_state(),'python_rng':random.getstate()}


def write_csv(path,rows):
    path.parent.mkdir(parents=True,exist_ok=True)
    temp=path.with_suffix('.tmp')
    with temp.open('w',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=list(rows[0]))
        writer.writeheader();writer.writerows(rows)
    temp.replace(path)



