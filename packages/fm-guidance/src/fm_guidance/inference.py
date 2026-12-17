"""Public fixed-topology array API for conformational motion."""
from dataclasses import dataclass
import copy
from pathlib import Path

import numpy as np
import torch
from rdkit import Chem
from torch_geometric.data import Batch

from ._core.datasets.data_utils import modify_conformer, set_time
from ._model import Network, read_checkpoint
from ._receptor import update_receptor
from .features import ESMFeatures, build_graph, ligand_molecule, protein_mapping, topology
from .jacobian import atomic_velocity, forcefm_jacobian


def coordinates(values):
    if isinstance(values,torch.Tensor):
        values=values.detach().cpu().numpy()
    a=np.asarray(values,dtype=np.float64)
    if a.ndim!=2 or a.shape[1]!=3 or not np.isfinite(a).all():
        raise ValueError('Coordinates must be a finite (N, 3) array in Å')
    return a


def indices(values, shape):
    i=np.asarray(values)
    if i.shape!=shape or i.dtype.kind not in 'iu' or (i<0).any() or np.unique(i).size!=i.size:
        raise ValueError(f'Expected distinct nonnegative integer atom indices of shape {shape}')
    out=i.astype(np.int64,copy=True)
    out.setflags(write=False)
    return out


@dataclass(frozen=True)
class PreparedSystem:
    protein_indices: np.ndarray
    ligand_indices: np.ndarray
    torsion_edges: np.ndarray
    _graph: object
    _torsion_masks: np.ndarray


@dataclass(frozen=True)
class Prediction:
    translation: np.ndarray
    rotation: np.ndarray
    torsion: np.ndarray
    atomic_velocity: np.ndarray
    ligand_indices: np.ndarray
    protein_indices: np.ndarray
    torsion_edges: np.ndarray
    flow_time: float
    atomic_rms_speed: float
    near_zero: bool
    weights: str
    coordinate_unit: str='angstrom'
    time_unit: str='dimensionless_flow_time'


@dataclass(frozen=True)
class FlowTrajectory:
    times: np.ndarray
    ligand_positions: np.ndarray
    ligand_indices: np.ndarray
    weights: str
    coordinate_unit: str='angstrom'


class GuidanceModel:
    def __init__(self, network, device, weights):
        self._network=network.to(device).eval()
        self.device=torch.device(device)
        self.weights=weights
        self._vector=self._network.ema if weights=='ema' else self._network.model

    @classmethod
    def from_checkpoint(cls, checkpoint, device='cpu', weights=None):
        """Load a trusted M2-Large or TA-M2 checkpoint once."""
        state=read_checkpoint(checkpoint)
        weights=weights or ('raw' if 'run' in state else 'ema')
        net=Network()
        if weights not in ('raw','ema'):
            raise ValueError('weights must be raw or ema')
        net.model.load_state_dict(state['model'])
        net.ema.load_state_dict(state['ema'])
        return cls(net,device,weights)

    def prepare_system(self, *, protein=None, ligand=None, embeddings=None, esm_cache=None,
                       esm_weights=None, graph=None, graph_ligand=None,
                       protein_indices=None, ligand_indices=None):
        """Prepare immutable atom maps and a CPU static graph for repeated predictions."""
        if graph is None:
            if protein is None or ligand is None:
                raise ValueError('Supply protein PDB and ligand SDF, or a cached graph and its molecule')
            features=embeddings if embeddings is not None else ESMFeatures(esm_cache,esm_weights,self.device)
            base,mol=build_graph(protein,ligand,features)
        else:
            base=(torch.load(graph,map_location='cpu',weights_only=False)
                  if isinstance(graph,(str,Path)) else copy.deepcopy(graph))
            if graph_ligand is None:
                raise ValueError('Supply graph_ligand in the cached model atom order')
            reference=(torch.load(graph_ligand,map_location='cpu',weights_only=False)
                       if isinstance(graph_ligand,(str,Path)) else graph_ligand)
            mol=Chem.RemoveHs(reference)
            if ligand is not None and topology(Chem.RemoveHs(ligand_molecule(ligand)))!=topology(mol):
                raise ValueError('Supplied ligand identity or ordering differs from the cached graph')
        n=mol.GetNumAtoms()
        p=base['receptor'].num_nodes
        if base['ligand'].num_nodes!=n or mol.GetNumHeavyAtoms()!=n or base['receptor'].x.shape[1]!=1281:
            raise ValueError('Incompatible heavy-atom ligand or ESM receptor graph')
        ligand_graph=base['ligand','ligand'].edge_index
        from rdkit.Chem.rdchem import BondType
        types=[BondType.SINGLE,BondType.DOUBLE,BondType.TRIPLE,BondType.AROMATIC]
        if tuple(sorted((min(int(a),int(b)),max(int(a),int(b)),str(types[int(kind)]))
                        for (a,b),kind in zip(ligand_graph.T,base['ligand','ligand'].edge_attr.argmax(1))
                        if a<b))!=topology(mol)[1]:
            raise ValueError('Cached ligand bond topology or atom order does not match')
        if 'orig_pos' in base['ligand']:
            del base['ligand'].orig_pos
        if 'rmsd_matching' in base:
            del base.rmsd_matching
        edges=base['ligand','ligand'].edge_index.T[base['ligand'].edge_mask].cpu().numpy().copy()
        edges.setflags(write=False)
        masks=base['ligand'].mask_rotate
        masks=masks if isinstance(masks,np.ndarray) else masks[0]
        if protein_indices is None:
            protein_indices=protein_mapping(protein,base) if protein else np.arange(3*p).reshape(p,3)
        return PreparedSystem(indices(protein_indices,(p,3)),
                              indices(np.arange(n) if ligand_indices is None else ligand_indices,(n,)),
                              edges,base,np.array(masks,dtype=bool,copy=True))

    def _input(self,system,protein_positions,ligand_positions):
        p=coordinates(protein_positions)
        q=coordinates(ligand_positions)
        if system.protein_indices.max()>=len(p) or system.ligand_indices.max()>=len(q):
            raise ValueError('Coordinate array is too short for the prepared atom mapping')
        graph=update_receptor(system._graph,p,system.protein_indices)
        return graph,q[system.ligand_indices]

    def _prepare_graph(self,graph,q):
        view=copy.deepcopy(graph)
        center=np.asarray(view.original_center).reshape(3)
        view['ligand'].pos=torch.as_tensor(q-center,dtype=torch.float32)
        view.num_torsions=torch.tensor([int(view['ligand'].edge_mask.sum())],dtype=torch.long)
        return view,center

    def _predict(self,system,graph,q,t):
        g,_=self._prepare_graph(graph,q)
        batch=Batch.from_data_list([g]).to(self.device)
        set_time(batch,t,t,t,1,False,self.device)
        with torch.no_grad():
            tr,rot,tor=self._vector(batch)
        tr,rot,tor=tr[0].cpu(),rot[0].cpu(),tor.cpu()
        jac=forcefm_jacobian(torch.as_tensor(q,dtype=torch.float32),
                             system.torsion_edges.copy(),system._torsion_masks)
        field=atomic_velocity(jac,tr,rot,tor).numpy()
        if not all(np.isfinite(v).all() for v in (tr.numpy(),rot.numpy(),tor.numpy(),field)):
            raise FloatingPointError('Nonfinite model velocity')
        rms=float(np.linalg.norm(field)/np.sqrt(len(field)))
        return Prediction(tr.numpy(),rot.numpy(),tor.numpy(),field,system.ligand_indices,
                          system.protein_indices,system.torsion_edges,t,rms,rms<=1e-6,self.weights)

    def predict(self,system,protein_positions,ligand_positions,flow_time=0.0):
        t=float(flow_time)
        if not 0<=t<=1:
            raise ValueError('flow_time must be finite and in [0, 1]')
        g,q=self._input(system,protein_positions,ligand_positions)
        return self._predict(system,g,q,t)

    def _update(self,graph,q,result,step):
        g,c=self._prepare_graph(graph,q)
        moved=modify_conformer(g,torch.as_tensor(result.translation*step).reshape(1,3),
                              torch.as_tensor(result.rotation*step),result.torsion*step)
        return moved['ligand'].pos.numpy()+c

    def virtual_step(self,system,protein_positions,ligand_positions,flow_time=0.,step_size=.05):
        dt=float(step_size)
        if not np.isfinite(dt) or dt<0 or not 0<=float(flow_time)<=1:
            raise ValueError('Expected nonnegative finite step size and flow time in [0, 1]')
        g,q=self._input(system,protein_positions,ligand_positions)
        result=self._predict(system,g,q,float(flow_time))
        return self._update(g,q,result,dt),result

    def integrate(self,system,protein_positions,ligand_positions,steps=200):
        if type(steps) is not int or steps<=0:
            raise ValueError('steps must be a positive integer')
        graph,q=self._input(system,protein_positions,ligand_positions)
        poses=[q.copy()]
        times=np.linspace(0,1,steps+1)
        for k in range(steps):
            result=self._predict(system,graph,q,float(times[k]))
            q=self._update(graph,q,result,1./steps)
            poses.append(q)
        return FlowTrajectory(times,np.stack(poses),system.ligand_indices,self.weights)
