"""Geometric held-out checks for training and adaptation."""
from pathlib import Path
import numpy as np
import torch

from ._batch import make_batch
from ._loss import atomic_loss
from .jacobian import forcefm_jacobian
from .preparation import graph_path


def atomic_validation(manifest):
    """Evaluate caller-supplied, independently frozen target banks with EMA."""
    import csv
    path=Path(manifest).resolve()
    with path.open() as f:
        rows=list(csv.DictReader(f))
    if not rows:
        raise ValueError('Empty validation manifest')
    def evaluate(model,device,graphs):
        from .finetuning import sample
        losses=[]
        with torch.no_grad():
            for row in rows:
                graph=torch.load(graph_path(graphs,row['id']),map_location='cpu',weights_only=False)
                for key in ('orig_pos',):
                    if key in graph['ligand']: del graph['ligand'][key]
                if 'rmsd_matching' in graph: del graph.rmsd_matching
                with np.load(path.parent/row['bank']) as data:
                    block={k:data[k] for k in data.files}
                for i in range(len(block['time'])):
                    batch,jac=make_batch([sample(graph,block,i)],device)
                    losses.append(float(atomic_loss(*model(batch),batch,jac)[0]))
        return float(np.mean(losses))
    return evaluate


def local_guidance(model,system,bank,ligand,output):
    """RMSD change and kinematic oracle cosine on the archived comparison poses."""
    import csv
    with np.load(bank) as src:
        center=np.asarray(system._graph.original_center).reshape(3)
        poses=src['initial_positions_A']+center
        native=src['crystal_native_positions_A']+center
        labels=src['region'] if 'region' in src else ['unspecified']*len(poses)
    permutations=np.asarray(ligand.GetSubstructMatches(ligand,uniquify=False,maxMatches=512,useChirality=True))
    targets=native[permutations]
    rows=[]
    for i,(coords,region) in enumerate(zip(poses,labels)):
        # The manuscript adaptation evaluation uses the static prepared receptor.
        graph=system._graph
        result=model._predict(system,graph,coords,0.)
        def rms(x):
            return np.sqrt(np.square(x-targets).sum(axis=-1).mean(axis=-1)).min()
        choice=np.square(coords-targets).sum(axis=(1,2)).argmin()
        jac=forcefm_jacobian(torch.as_tensor(coords,dtype=torch.float64),system.torsion_edges.copy(),
                             system._torsion_masks).numpy().reshape(3*len(coords),-1)
        displacement=(targets[choice]-coords).ravel()
        oracle=jac@np.linalg.lstsq(jac,displacement,rcond=1e-6)[0]
        vector=result.atomic_velocity.ravel()
        denominator=np.linalg.norm(oracle)*np.linalg.norm(vector)
        for label,budget in (('step_0.05',None),('matched_0.1A',.1)):
            scale=.05 if budget is None else (budget/result.atomic_rms_speed if result.atomic_rms_speed>=1e-9 else 0.)
            if budget is not None and scale==0:
                moved,actual=coords.copy(),0.
            else:
                for _ in range(1 if budget is None else 6):
                    moved=model._update(graph,coords,result,scale)
                    actual=np.linalg.norm(moved-coords)/np.sqrt(len(coords))
                    if budget is None or abs(actual-budget)<1e-4 or actual<1e-9:
                        break
                    scale*=budget/actual
            before,after=rms(coords),rms(moved)
            rows.append(dict(pose=i,region=str(region),update=label,initial_rmsd_A=before,
                             stepped_rmsd_A=after,improvement_A=before-after,
                             atomic_velocity_cosine=np.dot(oracle,vector)/denominator if denominator>1e-10 else '',
                             atomic_RMS_displacement_A=actual))
    with Path(output).open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
