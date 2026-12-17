import hashlib, random, time
import numpy as np
import torch
from rdkit import rdBase
from .jacobian import forcefm_jacobian, atomic_velocity

def schedule(block, seed):
    rng=np.random.default_rng(seed)
    names=np.asarray(['near_native']*4+['local']*7+
                     ['intermediate']*6+['entrance']*3)
    rng.shuffle(names)
    zero=np.zeros(20,bool)
    counts={'near_native':2,'local':4 if block%2==0 else 3,
            'intermediate':3,'entrance':1 if block%2==0 else 2}
    for name,count in counts.items():
        candidates=np.flatnonzero(names==name)
        zero[rng.choice(candidates,count,replace=False)]=True
    assert zero.sum()==10
    return names,zero

def one(prior,index,block,attempts,pose_cache):
    row=prior.rows[index];ident=row['id']
    seed=int(hashlib.sha256(f'M2Large-42-{ident}-{block}'.encode()).hexdigest()[:8],16)
    random.seed(seed);np.random.seed(seed);torch.manual_seed(seed)
    rdBase.SeedRandomNumberGenerator(seed)
    categories,zero=schedule(block,seed)
    fields={key:[] for key in ('positions_A','u_tr','u_rot','u_tor','u_atomic',
        'time','category','sample_type','region','actual_translation_A',
        'actual_rotation_deg','max_abs_torsion_deg','proposals','replayed_from_block0')}
    before={cat:values.copy() for cat,values in prior.rejections.items()}
    start=time.time()
    failed=[]
    reused=[]
    for slot,(cat,is_zero) in enumerate(zip(categories,zero)):
        accepted=None
        for attempt in range(1,attempts+1):
            accepted=prior.propose(index,str(cat),time=0.0 if is_zero else None)
            if accepted is not None:
                break
        if accepted is None:
            # A previously accepted pose from this same complex, category,
            # and flow-time stratum may be replayed. This preserves the
            # frozen sampling design without accepting a collision or
            # substituting an easier complex. The audit records every reuse.
            if block == 0:
                failed.append({'slot':block*20+slot,'category':str(cat),
                               'attempts':attempts})
                break
            prior_file=pose_cache/f'block_00/{ident}.npz'
            with np.load(prior_file) as prior_samples:
                match=np.flatnonzero((prior_samples['category'].astype(str)==str(cat)) &
                    (prior_samples['sample_type'].astype(str)==
                     ('time_zero' if is_zero else 'continuous')))
                if not len(match):
                    failed.append({'slot':block*20+slot,'category':str(cat),
                                   'attempts':attempts,'reason':'no_same_stratum_cached_pose'})
                    break
                chosen=int(match[(block+slot)%len(match)])
                for key in fields:
                    if key=='replayed_from_block0':
                        fields[key].append(1)
                        continue
                    fields[key].append(prior_samples[key][chosen].copy())
                reused.append({'slot':block*20+slot,'category':str(cat),
                               'sample_type':'time_zero' if is_zero else 'continuous',
                               'source_block':0,'source_slot':chosen,'attempts':attempts})
            continue
        graph,diag=accepted
        edges=graph['ligand','ligand'].edge_index.T[graph['ligand'].edge_mask]
        masks=graph['ligand'].mask_rotate if isinstance(graph['ligand'].mask_rotate,np.ndarray) \
            else graph['ligand'].mask_rotate[0]
        jac=forcefm_jacobian(graph['ligand'].pos,edges,masks)
        velocity=atomic_velocity(jac,graph.u_tr[0],graph.u_rot[0],graph.u_tor)
        values={
            'positions_A':graph['ligand'].pos.numpy().astype('float32'),
            'u_tr':graph.u_tr.numpy().reshape(3).astype('float32'),
            'u_rot':graph.u_rot.numpy().reshape(3).astype('float32'),
            'u_tor':graph.u_tor.numpy().astype('float32'),
            'u_atomic':velocity.numpy().astype('float32'),
            'time':diag['flow_time'], 'category':str(cat),
            'sample_type':'time_zero' if is_zero else 'continuous',
            'region':diag['region'],
            'actual_translation_A':diag['actual_translation_A'],
            'actual_rotation_deg':diag['actual_rotation_deg'],
            'max_abs_torsion_deg':diag['max_abs_torsion_deg'],
            'proposals':attempt,
            'replayed_from_block0':0,
        }
        for key,value in values.items():
            fields[key].append(value)
    rejection={cat:{key:prior.rejections[cat][key]-before[cat][key]
                    for key in prior.rejections[cat]} for cat in before}
    info={'id':ident,'block':block,'samples':len(fields['time']),
          'status':'PASS' if not failed else 'INFEASIBLE',
          'failed_slots':failed,'cached_reuse':reused,
          'rejections':rejection,'elapsed_s':time.time()-start}
    return fields,info
