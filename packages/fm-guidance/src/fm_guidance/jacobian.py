"""Differential of the official ForceFM conformer update at zero motion.

The source applies rigid rotation about the ligand centroid, sequential bond
rotations, then Kabsch realignment of the torsion-modified structure to the
rigidly moved one. At zero increment, Kabsch removes the least-squares rigid
component of every torsional displacement. This module implements that
differential with Torch operations only.
"""
from __future__ import annotations

import numpy as np
import torch


def _rotational_fit(positions: torch.Tensor, velocity: torch.Tensor) -> torch.Tensor:
    """Return least-squares angular velocity for N×3 or N×3×K fields."""
    centered=positions-positions.mean(dim=0,keepdim=True)
    eye=torch.eye(3,device=positions.device,dtype=positions.dtype)
    inertia=(centered.square().sum(dim=1).sum()*eye-centered.T@centered)
    if velocity.ndim==2:
        centered_v=velocity-velocity.mean(dim=0,keepdim=True)
        rhs=torch.cross(centered,centered_v,dim=1).sum(dim=0)
    else:
        centered_v=velocity-velocity.mean(dim=0,keepdim=True)
        rhs=torch.cross(centered[:,:,None].expand_as(centered_v),centered_v,dim=1).sum(dim=0)
    return torch.linalg.pinv(inertia,hermitian=True)@rhs


def forcefm_jacobian(positions: torch.Tensor, edges: torch.Tensor,
                     masks: np.ndarray | torch.Tensor) -> torch.Tensor:
    """Return J with shape (N, 3, 6+torsions), in source atom order.

    ``edges`` are the directed rotatable bonds selected by source edge_mask.
    ``masks`` identify the rotating fragment for each directed bond.
    """
    if positions.ndim!=2 or positions.shape[1]!=3:
        raise ValueError('positions must have shape (N,3)')
    n=positions.shape[0]
    edges=torch.as_tensor(edges,device=positions.device,dtype=torch.long).reshape(-1,2)
    masks=torch.as_tensor(masks,device=positions.device,dtype=torch.bool).reshape(len(edges),n)
    center=positions.mean(dim=0,keepdim=True)
    rel=positions-center
    jac=torch.zeros((n,3,6+len(edges)),device=positions.device,dtype=positions.dtype)
    jac[:,:,:3]=torch.eye(3,device=positions.device,dtype=positions.dtype)[None]
    basis=torch.eye(3,device=positions.device,dtype=positions.dtype)
    jac[:,:,3:6]=torch.cross(basis[None,:,:].expand(n,-1,-1),rel[:,None,:].expand(-1,3,-1),dim=2).transpose(1,2)
    for k,(u,v) in enumerate(edges.tolist()):
        if masks[k,u] or not masks[k,v]:
            raise ValueError('rotatable bond mask disagrees with ForceFM axis convention')
        axis=positions[u]-positions[v]
        axis=axis/torch.linalg.vector_norm(axis).clamp_min(1e-8)
        raw=torch.cross(axis.expand(n,-1),positions-positions[v],dim=1)
        raw=raw*masks[k,:,None]
        mean=raw.mean(dim=0,keepdim=True)
        omega=_rotational_fit(positions,raw)
        jac[:,:,6+k]=raw-mean-torch.cross(omega.expand(n,-1),rel,dim=1)
    return jac


def atomic_velocity(jacobian: torch.Tensor, translation: torch.Tensor,
                    rotation: torch.Tensor, torsion: torch.Tensor) -> torch.Tensor:
    motion=torch.cat((translation.reshape(3),rotation.reshape(3),torsion.reshape(-1)))
    if jacobian.shape[-1]!=motion.numel():
        raise ValueError('motion dimension and Jacobian disagree')
    return torch.einsum('nic,c->ni',jacobian,motion)
