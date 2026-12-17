import copy
import numpy as np
import torch
from scipy.spatial import distance
from scipy.special import softmax
def update_receptor(graph, full_positions_A, n_ca_c):
    """Update every geometry-dependent ForceFM receptor input per MD parent."""
    g=copy.deepcopy(graph)
    xyz=np.asarray(full_positions_A,float)
    n=xyz[n_ca_c[:,0]];ca=xyz[n_ca_c[:,1]];c=xyz[n_ca_c[:,2]]
    center=ca.mean(0)
    local=ca-center
    dd=distance.cdist(local,local)
    src=[];dst=[];mu=[]
    for i in range(len(local)):
        neighbors=np.where((dd[i]<20.0)&(np.arange(len(local))!=i))[0]
        if not len(neighbors):neighbors=np.argsort(dd[i])[1:2]
        src.extend([i]*len(neighbors));dst.extend(neighbors.tolist())
        vec=local[i]-local[neighbors]
        d=dd[i,neighbors]
        sig=np.array([1.,2.,5.,10.,30.])[:,None]
        w=softmax(-d[None,:]**2/sig,axis=1)
        mean=w@vec
        denom=w@np.linalg.norm(vec,axis=1)
        mu.append(np.linalg.norm(mean,axis=1)/np.maximum(denom,1e-12))
    g['receptor'].pos=torch.as_tensor(local,dtype=torch.float32)
    g['receptor'].side_chain_vecs=torch.as_tensor(np.stack([n-ca,c-ca],axis=1),dtype=torch.float32)
    g['receptor'].mu_r_norm=torch.as_tensor(np.asarray(mu),dtype=torch.float32)
    g['receptor','rec_contact','receptor'].edge_index=torch.as_tensor([src,dst],dtype=torch.long)
    g.original_center=torch.as_tensor(center.reshape(1,3),dtype=torch.float32)
    return g
