# SPDX-License-Identifier: MIT
# Adapted from DiffDock, copyright (c) 2022 Gabriele Corso, Hannes Stärk, Bowen Jing.
# Source: https://github.com/gcorso/DiffDock/blob/3d45728415d2603dbceef5f6952817157f62d216/datasets/process_mols.py

"""Ligand bond and receptor C-alpha features for the fixed model architecture."""

import numpy as np
import torch
from Bio.PDB import PDBParser
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.rdchem import BondType
from scipy.spatial.distance import cdist
from scipy.special import softmax
from torch.nn.functional import one_hot

from .conformer_matching import get_torsion_angles, optimize_rotatable_bonds
from ..utils2.torsion import get_transformation_mask


_AMINO_ACIDS = (
    'ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE',
    'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR', 'VAL',
    'HIP', 'HIE', 'TPO', 'HID', 'LEV', 'MEU', 'PTR', 'GLV', 'CYT', 'SEP',
    'HIZ', 'CYM', 'GLM', 'ASQ', 'TYS', 'CYX', 'GLZ', 'misc',
)
_RING_SIZES = range(3, 9)
_ATOM_VOCABULARIES = (
    (*range(1, 119), 'misc'),
    ('CHI_UNSPECIFIED', 'CHI_TETRAHEDRAL_CW', 'CHI_TETRAHEDRAL_CCW', 'CHI_OTHER'),
    (*range(11), 'misc'),  # degree
    (*range(-5, 6), 'misc'),  # formal charge
    (*range(7), 'misc'),  # implicit valence
    (*range(9), 'misc'),  # hydrogen count
    (*range(5), 'misc'),  # radical electron count
    ('SP', 'SP2', 'SP3', 'SP3D', 'SP3D2', 'misc'),
    (False, True),  # aromaticity
    (*range(7), 'misc'),  # ring count
    *((False, True) for _ in _RING_SIZES),
)
_BOND_TYPES = {
    BondType.UNSPECIFIED: 0,
    BondType.SINGLE: 0,
    BondType.DOUBLE: 1,
    BondType.TRIPLE: 2,
    BondType.AROMATIC: 3,
}
_DISTANCE_SCALES = np.array([1.0, 2.0, 5.0, 10.0, 30.0])[:, None]
_BACKBONE = ('CA', 'N', 'C')

lig_feature_dims = ([len(vocabulary) for vocabulary in _ATOM_VOCABULARIES], 0)
rec_residue_feature_dims = ([len(_AMINO_ACIDS)], 0)


def _feature_index(vocabulary, value):
    try:
        return vocabulary.index(value)
    except ValueError:
        return len(vocabulary) - 1


def lig_atom_featurizer(mol):
    rings = mol.GetRingInfo()
    rows = []
    for atom in mol.GetAtoms():
        index = atom.GetIdx()
        implicit_valence = (
            atom.GetValence(Chem.ValenceType.IMPLICIT)
            if hasattr(Chem.Atom, 'GetValence') else atom.GetImplicitValence()
        )
        values = (
            atom.GetAtomicNum(), str(atom.GetChiralTag()), atom.GetTotalDegree(),
            atom.GetFormalCharge(), implicit_valence, atom.GetTotalNumHs(),
            atom.GetNumRadicalElectrons(), str(atom.GetHybridization()),
            atom.GetIsAromatic(), rings.NumAtomRings(index),
            *(rings.IsAtomInRingOfSize(index, size) for size in _RING_SIZES),
        )
        rows.append([
            _feature_index(vocabulary, value)
            for vocabulary, value in zip(_ATOM_VOCABULARIES, values, strict=True)
        ])
    return torch.tensor(rows, dtype=torch.long)


def parse_pdb_from_path(path):
    return PDBParser(QUIET=True).get_structure('receptor', path)[0]


def receptor_residues(chain):
    return [
        residue for residue in chain
        if residue.resname != 'HOH' and all(name in residue for name in _BACKBONE)
    ]


def extract_receptor_structure(receptor, lm_embedding_chains):
    """Filter incomplete residues and align embeddings in first-model chain order."""
    backbone = []
    features = []
    for chain_index, chain in enumerate(list(receptor)):
        residues = receptor_residues(chain)
        if not residues:
            receptor.detach_child(chain.id)
            continue
        residue_ids = {residue.id for residue in residues}
        for residue in list(chain):
            if residue.id not in residue_ids:
                chain.detach_child(residue.id)
        backbone.extend(
            [residue[name].coord for name in _BACKBONE] for residue in residues
        )
        if chain_index >= len(lm_embedding_chains):
            raise ValueError(f'Missing receptor embeddings for chain {chain.id!r}')
        embedding = lm_embedding_chains[chain_index]
        if isinstance(embedding, torch.Tensor):
            embedding = embedding.detach().cpu().numpy()
        embedding = np.asarray(embedding)
        if embedding.ndim != 2 or embedding.shape[0] != len(residues):
            raise ValueError(f'Receptor embeddings do not match residues in chain {chain.id!r}')
        features.append(embedding)
    if len(backbone) < 2:
        raise ValueError('Expected at least two receptor residues with N, CA and C atoms')
    ca, n, c = np.asarray(backbone, dtype=np.float64).transpose(1, 0, 2)
    return receptor, ca, n, c, np.concatenate(features, axis=0)


def get_lig_graph(mol, graph):
    rows, cols, types = [], [], []
    for bond in mol.GetBonds():
        start, end = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        rows.extend((start, end))
        cols.extend((end, start))
        types.extend((_BOND_TYPES[bond.GetBondType()],) * 2)

    graph['ligand'].x = lig_atom_featurizer(mol)
    graph['ligand'].pos = torch.from_numpy(mol.GetConformer().GetPositions()).float()
    bonds = graph['ligand', 'lig_bond', 'ligand']
    bonds.edge_index = torch.tensor([rows, cols], dtype=torch.long)
    bonds.edge_attr = one_hot(torch.tensor(types, dtype=torch.long), num_classes=4).float()


def generate_conformer(mol):
    """Embed with ETKDGv2, falling back to randomized coordinates and MMFF."""
    params = AllChem.ETKDGv2()
    if AllChem.EmbedMolecule(mol, params) != -1:
        return
    params.useRandomCoords = True
    conformer_id = AllChem.EmbedMolecule(mol, params)
    if conformer_id == -1:
        raise ValueError('RDKit could not generate a ligand conformer')
    AllChem.MMFFOptimizeMolecule(mol, confId=conformer_id)


def get_lig_graph_with_matching(mol, graph, *, matching):
    native = Chem.RemoveHs(mol)
    graph.rmsd_matching = 0
    conformer = native
    if matching:
        graph['ligand'].orig_pos = native.GetConformer().GetPositions()
        conformer = Chem.Mol(mol)
        conformer.RemoveAllConformers()
        conformer = Chem.AddHs(conformer)
        generate_conformer(conformer)
        conformer = Chem.RemoveHs(conformer)
        torsions = get_torsion_angles(native)
        if torsions:
            optimize_rotatable_bonds(conformer, native, torsions, popsize=20, maxiter=20)
        aligned = Chem.Mol(native)
        aligned.AddConformer(conformer.GetConformer())
        rmsds = []
        AllChem.AlignMolConformers(aligned, RMSlist=rmsds)
        conformer.RemoveAllConformers()
        conformer.AddConformer(aligned.GetConformers()[1])
        graph.rmsd_matching = rmsds[0]

    get_lig_graph(conformer, graph)
    edge_mask, mask_rotate = get_transformation_mask(graph)
    graph['ligand'].edge_mask = torch.from_numpy(edge_mask)
    graph['ligand'].mask_rotate = mask_rotate


def get_rec_graph(receptor, ca, n, c, graph, *, lm_embeddings):
    """Construct the directed 15 Å contact graph with up to 24 neighbors per residue."""
    distances = cdist(ca, ca)
    sources, targets, mean_norms = [], [], []
    for source, distance in enumerate(distances):
        neighbors = np.flatnonzero(distance < 15.0)
        neighbors = neighbors[neighbors != source]
        if len(neighbors) > 24 or not len(neighbors):
            by_distance = np.argsort(distance)
            neighbor_count = 24 if len(neighbors) else 1
            neighbors = by_distance[by_distance != source][:neighbor_count]
        sources.extend([source] * len(neighbors))
        targets.extend(neighbors)

        weights = softmax(-distance[neighbors][None, :] ** 2 / _DISTANCE_SCALES, axis=1)
        offsets = ca[source] - ca[neighbors]
        mean_length = weights @ np.linalg.norm(offsets, axis=1)
        mean_offset = np.linalg.norm(weights @ offsets, axis=1)
        mean_norms.append(np.divide(
            mean_offset, mean_length, out=np.zeros_like(mean_length), where=mean_length > 0,
        ))

    residue_types = [_feature_index(_AMINO_ACIDS, res.resname) for res in receptor.get_residues()]
    residue_features = torch.tensor(residue_types, dtype=torch.float32).view(-1, 1)
    node = graph['receptor']
    node.x = torch.cat((residue_features, torch.as_tensor(lm_embeddings)), dim=1)
    node.pos = torch.from_numpy(ca).float()
    node.mu_r_norm = torch.from_numpy(np.asarray(mean_norms, dtype=np.float32))
    node.side_chain_vecs = torch.from_numpy(np.stack((n - ca, c - ca), axis=1)).float()
    graph['receptor', 'rec_contact', 'receptor'].edge_index = torch.tensor(
        [sources, targets], dtype=torch.long,
    )
