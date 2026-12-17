import torch
from torch_geometric.data import Batch
def make_batch(samples,device='cuda'):
    graphs,times,jacobians=zip(*samples)
    batch=Batch.from_data_list(list(graphs)).to(device)
    t=torch.as_tensor(times,dtype=torch.float32,device=device)
    batch.complex_t={k:t for k in ('tr','rot','tor')}
    for typ in ('ligand','receptor'):
        node_t=t[batch[typ].batch]
        batch[typ].node_t={k:node_t for k in ('tr','rot','tor')}
    return batch,[j.to(device) for j in jacobians]
