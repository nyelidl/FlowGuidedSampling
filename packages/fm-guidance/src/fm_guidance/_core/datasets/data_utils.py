"""Graph updates shared by the explicit flow path and virtual integration."""

import torch

from ..utils2.geometry import axis_angle_to_matrix, rigid_transform_Kabsch_3D_torch
from ..utils2.torsion import modify_conformer_torsion_angles


def modify_conformer(data, tr_update, rot_update, torsion_updates):
    """Apply a rigid update, then aligned flexible updates, to ligand rows."""
    ligand = data["ligand"]
    pos = ligand.pos
    translation = torch.as_tensor(tr_update, dtype=pos.dtype, device=pos.device).reshape(1, 3)
    rotation_vector = torch.as_tensor(rot_update, dtype=pos.dtype, device=pos.device).reshape(3)
    centroid = pos.mean(dim=0, keepdim=True)
    rotation = axis_angle_to_matrix(rotation_vector)
    rigid = (pos - centroid) @ rotation.T + translation + centroid
    if torsion_updates is None:
        ligand.pos = rigid
        return data

    directed_bonds = data["ligand", "ligand"].edge_index.T
    flexible = modify_conformer_torsion_angles(
        rigid, directed_bonds[ligand.edge_mask], ligand.mask_rotate, torsion_updates
    )
    alignment, shift = rigid_transform_Kabsch_3D_torch(flexible.T, rigid.T)
    ligand.pos = flexible @ alignment.T + shift.T
    return data


def set_time(data, t_tr, t_rot, t_tor, batchsize, all_atoms, device):
    """Attach each flow time to the complex and its node stores."""
    times = {"tr": t_tr, "rot": t_rot, "tor": t_tor}
    node_stores = ("ligand", "receptor", "atom") if all_atoms else ("ligand", "receptor")
    for node_type in node_stores:
        nodes = data[node_type]
        nodes.node_t = {
            key: time * torch.ones(nodes.num_nodes, device=device)
            for key, time in times.items()
        }
    data.complex_t = {
        key: time * torch.ones(batchsize, device=device)
        for key, time in times.items()
    }
