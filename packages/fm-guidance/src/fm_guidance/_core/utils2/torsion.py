"""Directed torsion masks and sequential bond rotations."""

import networkx as nx
import numpy as np
import torch
from scipy.spatial.transform import Rotation
from torch_geometric.utils import to_networkx


# get_transformation_mask is from DiffDock utils/torsion.py at
# 3d45728415d2603dbceef5f6952817157f62d216 (MIT).
# Copyright (c) 2022 Gabriele Corso, Hannes Stärk, Bowen Jing.
# See THIRD_PARTY_NOTICES.md for the license.
def get_transformation_mask(pyg_data):
    G = to_networkx(pyg_data.to_homogeneous(), to_undirected=False)
    to_rotate = []
    edges = pyg_data['ligand', 'ligand'].edge_index.T.numpy()
    for i in range(0, edges.shape[0], 2):
        assert edges[i, 0] == edges[i+1, 1]

        G2 = G.to_undirected()
        G2.remove_edge(*edges[i])
        if not nx.is_connected(G2):
            l = list(sorted(nx.connected_components(G2), key=len)[0])
            if len(l) > 1:
                if edges[i, 0] in l:
                    to_rotate.append([])
                    to_rotate.append(l)
                else:
                    to_rotate.append(l)
                    to_rotate.append([])
                continue
        to_rotate.append([])
        to_rotate.append([])

    mask_edges = np.asarray([0 if len(l) == 0 else 1 for l in to_rotate], dtype=bool)
    mask_rotate = np.zeros((np.sum(mask_edges), len(G.nodes())), dtype=bool)
    idx = 0
    for i in range(len(G.edges())):
        if mask_edges[i]:
            mask_rotate[idx][np.asarray(to_rotate[i], dtype=int)] = True
            idx += 1

    return mask_edges, mask_rotate


def modify_conformer_torsion_angles(pos, edge_index, mask_rotate, torsion_updates):
    """Rotate each moving atom set around its current directed bond axis."""
    coordinates = pos.detach().cpu().numpy().copy()
    edges = edge_index.detach().cpu().numpy()
    if isinstance(mask_rotate, list):
        mask_rotate = mask_rotate[0]
    if isinstance(mask_rotate, torch.Tensor):
        mask_rotate = mask_rotate.detach().cpu().numpy()
    if isinstance(torsion_updates, torch.Tensor):
        torsion_updates = torsion_updates.detach().cpu().numpy()
    if len(edges) != len(torsion_updates) or mask_rotate.shape != (len(edges), len(pos)):
        raise ValueError("Expected one torsion update and one atom mask per directed rotatable bond")

    for (fixed, moving), mask, angle in zip(edges, mask_rotate, torsion_updates):
        if angle == 0:
            continue
        if mask[fixed] or not mask[moving]:
            raise ValueError("The moving side must contain only the receiving endpoint of the bond")
        pivot = coordinates[moving].copy()
        axis = coordinates[fixed] - pivot
        rotation = Rotation.from_rotvec(axis * angle / np.linalg.norm(axis)).as_matrix()
        coordinates[mask] = (coordinates[mask] - pivot) @ rotation.T + pivot
    return torch.from_numpy(coordinates).to(pos)
