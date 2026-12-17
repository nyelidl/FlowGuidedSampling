# SPDX-License-Identifier: MIT
# Adapted from DiffDock, copyright (c) 2022 Gabriele Corso, Hannes Stärk, Bowen Jing.
# DiffDock traces these routines to Torsional Diffusion, copyright (c) 2022 Bowen Jing, Gabriele Corso.
# Sources:
# https://github.com/gcorso/DiffDock/blob/3d45728415d2603dbceef5f6952817157f62d216/datasets/conformer_matching.py
# https://github.com/gcorso/torsional-diffusion/blob/5f713b42d7000307655f272471014c6127ea59be/utils/standardization.py

"""Match a generated ligand conformer to the native structure in torsion space."""

import networkx as nx
import numpy as np
from rdkit.Chem import AllChem, rdMolTransforms
from scipy.optimize import differential_evolution


def get_torsion_angles(mol):
    """Pick one dihedral for each bond with atoms on both sides and no ring."""
    graph = nx.Graph()
    graph.add_nodes_from(range(mol.GetNumAtoms()))
    graph.add_edges_from((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()) for bond in mol.GetBonds())
    bridges = {frozenset(edge) for edge in nx.bridges(graph)}
    torsions = []
    for left, right in graph.edges:
        if frozenset((left, right)) not in bridges or min(graph.degree(left), graph.degree(right)) < 2:
            continue
        outer_left = next(neighbor for neighbor in graph[left] if neighbor != right)
        outer_right = next(neighbor for neighbor in graph[right] if neighbor != left)
        torsions.append((outer_left, left, right, outer_right))
    return torsions


def optimize_rotatable_bonds(mol, native, torsions, *, popsize, maxiter):
    """Run the DiffDock matching objective on the probe conformer in place."""
    conformer = mol.GetConformer()

    def score(angles):
        for torsion, angle in zip(torsions, angles, strict=True):
            rdMolTransforms.SetDihedralRad(conformer, *torsion, angle)
        return AllChem.AlignMol(mol, native)

    # DiffDock graph preparation uses the probe left by the last objective call.
    differential_evolution(
        score, [(-np.pi, np.pi)] * len(torsions), popsize=popsize, maxiter=maxiter,
        mutation=(0.5, 1), recombination=0.8, seed=0,
    )
