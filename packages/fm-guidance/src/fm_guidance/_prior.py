"""Accessibility-screened, stratified perturbation proposal.

The explicit manifold transform defines each path and
target. Exit paths propose starting regions; they never define FM targets.
"""
from __future__ import annotations

import copy
import json
from pathlib import Path

import numpy as np
import torch
from rdkit import Chem
from rdkit.Chem import rdMolTransforms
from scipy.spatial import cKDTree

from ._geometry_check import geometry_check
from ._chemical import pdb_atoms
from ._core.datasets.noise import NoiseTransform

CATEGORIES = {
    'near_native': (0.03, 1.0, 30.0, 15.0),
    'local': (1.0, 3.0, 180.0, 45.0),
    'intermediate': (3.0, 5.0, 180.0, 90.0),
    'entrance': (5.0, 10.0, 180.0, 90.0),
}
FRACTIONS = {'near_native': .20, 'local': .35, 'intermediate': .30, 'entrance': .15}


def unit_vector():
    vec = np.random.normal(size=3)
    return vec / np.linalg.norm(vec)


def rigid_fit_angle_degrees(reference, position):
    x = np.asarray(reference) - np.asarray(reference).mean(0)
    y = np.asarray(position) - np.asarray(position).mean(0)
    u, _, vt = np.linalg.svd(x.T @ y)
    sign = np.linalg.det(u @ vt)
    rotation = u @ np.diag([1.0, 1.0, 1.0 if sign >= 0 else -1.0]) @ vt
    return float(np.rad2deg(np.arccos(np.clip((np.trace(rotation)-1)/2, -1, 1))))


def actual_torsion_changes_degrees(mol, reference, position, edges):
    native = Chem.Mol(mol)
    moved = Chem.Mol(mol)
    for atom, xyz in enumerate(reference):
        native.GetConformer().SetAtomPosition(atom, tuple(map(float,xyz)))
    for atom, xyz in enumerate(position):
        moved.GetConformer().SetAtomPosition(atom, tuple(map(float,xyz)))
    changes=[]
    for u,v in np.asarray(edges,int):
        left=next((a.GetIdx() for a in mol.GetAtomWithIdx(int(u)).GetNeighbors()
                   if a.GetIdx()!=v),None)
        right=next((a.GetIdx() for a in mol.GetAtomWithIdx(int(v)).GetNeighbors()
                    if a.GetIdx()!=u),None)
        if left is None or right is None:continue
        atoms=(left,int(u),int(v),right)
        before=rdMolTransforms.GetDihedralDeg(native.GetConformer(),*atoms)
        after=rdMolTransforms.GetDihedralDeg(moved.GetConformer(),*atoms)
        changes.append((after-before+180)%360-180)
    return np.asarray(changes,float)


class AccessibleMultiScalePrior:
    def __init__(self, rows, graphs, paths):
        self.rows, self.graphs, self.paths = rows, Path(graphs), Path(paths)
        self.transform = NoiseTransform(lambda *_: (8.,1.55,3.14), False, False)
        self.severe_clash_A = 1.5
        self.cache = {}
        self.accepted = self.proposed = 0
        self.rejections = {category: {'proposed': 0, 'accepted': 0,
                          'endpoint': 0, 'interpolation': 0, 'geometry': 0,
                          'path_unavailable': 0} for category in CATEGORIES}
        self.mol_cache = {}

    def _source(self, row):
        ident = row['id']
        if ident not in self.cache:
            graph = torch.load(self.graphs / f'heterograph_{ident}.pt', map_location='cpu', weights_only=False)
            atoms = pdb_atoms(Path(row['source_dir']) / f'{ident}_protein.pdb')
            xyz = np.asarray([atom[3] for atom in atoms if atom[0]=='ATOM'],float)
            self.cache[ident] = graph, cKDTree(xyz - graph.original_center.numpy())
        return self.cache[ident]

    def _valid(self, positions, tree):
        return bool(np.isfinite(positions).all() and tree.query(positions,k=1)[0].min() >= self.severe_clash_A)

    def _chemistry(self, row):
        ident = row['id']
        if ident not in self.mol_cache:
            filename = Path(row['source_dir']) / f'{ident}_ligand_refined.sdf'
            mol = Chem.SDMolSupplier(str(filename), removeHs=True, sanitize=True)[0]
            if mol is None:
                raise ValueError(f'cannot read ligand {ident}')
            native = np.asarray(mol.GetConformer().GetPositions(), float)
            if len(native) != len(self._source(row)[0]['ligand'].pos):
                raise ValueError(f'ligand atom mapping mismatch {ident}')
            dist = Chem.GetDistanceMatrix(mol)
            nonbonded = np.asarray([(i,j) for i in range(len(native))
                                    for j in range(i+1,len(native)) if dist[i,j] >= 3], int)
            self.mol_cache[ident] = mol, nonbonded
        return self.mol_cache[ident]

    def _proposal(self, row, category, n_tor, distance_range=None, angle_limit=None):
        lower, upper, angle_max, torsion_max = CATEGORIES[category]
        if distance_range is not None:
            lower,upper=distance_range
        if angle_limit is not None:
            angle_max=angle_limit
        radius = np.random.uniform(lower, upper)
        direction = unit_vector()
        if category == 'entrance':
            filename = self.paths / f"{row['id']}.json"
            if not filename.exists():
                raise FileNotFoundError(filename)
            path = json.loads(filename.read_text())
            direction = np.asarray(path['direction'], float)
            direction /= np.linalg.norm(direction)
        tr = radius * direction
        # Exact axis-angle representation; uniform axes and stratified angle.
        angle = np.deg2rad(np.random.uniform(0.5, angle_max))
        rot = angle * unit_vector()
        tor = np.deg2rad(np.random.uniform(-torsion_max, torsion_max, n_tor))
        return tr, rot, tor, radius, np.rad2deg(angle)

    def _geometry_valid(self, position, native, mol, nonbonded):
        check = geometry_check(position, native, mol)
        if not check['geometry_valid']:
            return False
        if len(nonbonded):
            pair_dist = np.linalg.norm(position[nonbonded[:,0]] - position[nonbonded[:,1]], axis=1)
            native_dist = np.linalg.norm(native[nonbonded[:,0]] - native[nonbonded[:,1]], axis=1)
            if np.any((pair_dist < 1.5) & (pair_dist < native_dist - 0.1)):
                return False
        return True

    def propose(self, index, category, time=None, distance_range=None, angle_limit=None):
        if category not in CATEGORIES:
            raise ValueError(category)
        row = self.rows[index]
        base, tree = self._source(row)
        mol, nonbonded = self._chemistry(row)
        native = np.asarray(base['ligand'].pos, float)
        n_tor = int(base['ligand'].edge_mask.sum())
        record = self.rejections[category]
        record['proposed'] += 1
        self.proposed += 1
        try:
            tr, rot, tor, proposed_radius, proposed_angle = self._proposal(
                row, category, n_tor, distance_range, angle_limit)
        except (FileNotFoundError, ValueError):
            record['path_unavailable'] += 1
            return None
        tr_t = torch.as_tensor(tr, dtype=torch.float32).reshape(1,3)
        rot_t = torch.as_tensor(rot, dtype=torch.float32)

        def at(t):
            return self.transform.apply_noise(copy.deepcopy(base), t, t, t,
                tr_update=tr_t, rot_update=rot_t, torsion_updates=tor)['ligand'].pos.numpy()

        start = at(0.0)
        if not self._valid(start, tree):
            record['endpoint'] += 1
            return None
        if not self._geometry_valid(start, native, mol, nonbonded):
            record['geometry'] += 1
            return None
        # Screen the actual ForceFM manifold path more densely than M0's
        # 21-point check. This is a discrete geometric screen, not a proof
        # that sub-grid collisions are impossible.
        for t in np.linspace(0, 1, 41)[1:]:
            current = at(float(t))
            distances = tree.query(current, k=1)[0]
            if np.min(distances) < self.severe_clash_A:
                record['interpolation'] += 1
                return None
            if not self._geometry_valid(current, native, mol, nonbonded):
                record['geometry'] += 1
                return None
        self.accepted += 1
        record['accepted'] += 1
        t = float(np.random.uniform()) if time is None else float(time)
        graph = self.transform.apply_noise(copy.deepcopy(base), t, t, t,
            tr_update=tr_t, rot_update=rot_t, torsion_updates=tor)
        actual_translation = float(np.linalg.norm(start.mean(0)-native.mean(0)))
        edges=base['ligand','ligand'].edge_index.T[base['ligand'].edge_mask]
        actual_torsion=actual_torsion_changes_degrees(mol,native,start,edges)
        path_length=None
        if category=='entrance':
            path_length=float(json.loads((self.paths/f"{row['id']}.json").read_text())['length_A'])
        region=('path_exterior' if path_length is not None and proposed_radius>=path_length
                else 'path_channel' if category=='entrance' else 'pocket_local')
        diagnostics = {'id': row['id'], 'category': category,
            'proposed_translation_A': proposed_radius,
            'actual_translation_A': actual_translation,
            'proposed_rotation_deg': proposed_angle,
            'actual_rotation_deg': rigid_fit_angle_degrees(native,start),
            'max_abs_torsion_deg': float(np.max(np.abs(actual_torsion))) if len(actual_torsion) else 0.0,
            'flow_time': t, 'region': region}
        return graph, diagnostics

