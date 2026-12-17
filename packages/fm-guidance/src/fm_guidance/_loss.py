import torch
from .jacobian import atomic_velocity
def atomic_loss(tr_pred,rot_pred,tor_pred,batch,jacobians):
    """Per-complex mean heavy-atom velocity squared error."""
    if len(jacobians)!=len(batch.num_torsions):
        raise ValueError('one Jacobian per complex required')
    offset=0;parts=[];predicted=[];targets=[]
    for i,(n,jac) in enumerate(zip(batch.num_torsions,jacobians)):
        n=int(n)
        p=atomic_velocity(jac,tr_pred[i],rot_pred[i],tor_pred[offset:offset+n])
        q=atomic_velocity(jac,batch.u_tr[i],batch.u_rot[i],batch.u_tor[offset:offset+n])
        parts.append((p-q).square().sum(dim=1).mean())
        predicted.append(p);targets.append(q)
        offset+=n
    return torch.stack(parts).mean(),predicted,targets
