"""Cartesian geometry. Positions and row-vector boxes use Å."""
from dataclasses import dataclass
from pathlib import Path
import numpy as np
import MDAnalysis as mda
import parmed

from .periodic import minimum_image, cell


@dataclass
class State:
    x: np.ndarray
    v: np.ndarray | None
    box: np.ndarray | None

    def validate(self, n):
        for label, array, shape in (("positions", self.x, (n, 3)),
                                    ("velocities", self.v, (n, 3)),
                                    ("box", self.box, (3, 3))):
            if array is None and label != "positions":
                continue
            if array is None or array.shape != shape or not np.isfinite(array).all():
                raise ValueError(f"Invalid {label}, expected finite {shape}")
        if self.box is not None and np.linalg.det(self.box) <= 0:
            raise ValueError("Periodic box must have positive volume")
        return self


def fit(mobile, reference):
    a, b = mobile.mean(0), reference.mean(0)
    u, _, vt = np.linalg.svd((mobile - a).T @ (reference - b))
    rotation = u @ np.diag([1, 1, np.sign(np.linalg.det(u @ vt))]) @ vt
    return rotation, b - a @ rotation


class MolecularSystem:
    def __init__(self, topology):
        self.path = Path(topology)
        try:
            self.structure = parmed.load_file(str(topology))
        except parmed.exceptions.FormatNotFound:
            self.structure = parmed.amber.AmberParm(str(topology))
        self.universe = mda.Universe(self.structure)
        self.n = len(self.structure.atoms)
        self.masses = self.universe.atoms.masses
        self.residues = self.universe.atoms.resindices
        self.bonds = self.universe.bonds.indices
        # Traverse every bonded component once, then reuse its ordered edges.
        adjacency = [[] for _ in range(self.n)]
        for a, b in self.bonds:
            adjacency[a].append(b)
            adjacency[b].append(a)
        seen = set()
        trees = []
        self.root_for_atom = np.arange(self.n)
        for atom in range(self.n):
            if atom in seen or not adjacency[atom]:
                continue
            parents, children = [], []
            queue = [atom]
            seen.add(atom)
            for parent in queue:
                for child in adjacency[parent]:
                    if child not in seen:
                        seen.add(child)
                        self.root_for_atom[child] = atom
                        queue.append(child)
                        parents.append(parent)
                        children.append(child)
            trees.extend(zip(parents,children))
        pairs=np.asarray(trees,dtype=int).reshape(-1,2)
        self.parents,self.children=pairs.T

    def select(self, expression, universe=None):
        universe = self.universe if universe is None else universe
        if isinstance(expression, list):
            ids = checked_indices(expression, len(universe.atoms))
        elif expression.startswith((":", "@", "!")):
            if universe is not self.universe:
                raise ValueError("Use MDAnalysis expressions or explicit indices for reference selections")
            ids = np.flatnonzero(parmed.amber.mask.AmberMask(self.structure, expression).Selection())
        else:
            ids = universe.select_atoms(expression).indices
        if len(ids) == 0:
            raise ValueError(f"Empty atom selection: {expression}")
        return np.asarray(ids, dtype=int)

    def whole(self, x, box, ids=None):
        out = np.array(x, float, copy=True)
        if box is None:
            return out
        periodic = cell(box)
        if ids is not None:
            # The manuscript reconstructs only bonds internal to each declared group.
            group = ids if isinstance(ids, BondGroup) else self.group(ids)
            parents, children = group.parents, group.children
            delta = periodic.image(x[children] - x[parents])
            for a, b, d in zip(parents, children, delta):
                out[b] = out[a] + d
            return out
        delta = periodic.image(x[self.children] - x[self.parents])
        for a, b, d in zip(self.parents,self.children,delta):
            out[b] = out[a] + d
        return out

    def group(self, ids):
        return BondGroup(ids, self.bonds)

    def center(self, x, ids, mode):
        return np.average(x[ids], axis=0, weights=self.masses[ids] if mode == "mass" else None)


class PeriodicGroup:
    """A group center relative to whole bonded fragments in the selected atoms."""

    def __init__(self, system, ids, mode):
        self.ids = ids
        fragments = system.root_for_atom[ids]
        self.fragments = [np.flatnonzero(fragments == i) for i in np.unique(fragments)]
        self.weights = system.masses[ids] if mode == "mass" else np.ones(len(ids))
        self.fragment_weights = np.array([self.weights[index].sum() for index in self.fragments])

    def image(self, whole, periodic, axis=None):
        x = whole[self.ids].copy()
        if periodic is None or len(self.fragments) == 1:
            return x
        active = np.ones(3, dtype=bool) if axis is None else np.abs(periodic.box @ axis) > 1e-8
        centers = np.stack([np.average(x[ids], axis=0, weights=self.weights[ids])
                            for ids in self.fragments])
        frac = centers @ periodic.inverse
        # The circular mean gives an image-invariant cluster anchor. Only
        # its active components must be defined for a planar projection.
        z = np.average(np.exp(2j*np.pi*frac[:, active]), axis=0, weights=self.fragment_weights)
        if np.any(np.abs(z) < .05):
            raise ValueError("Ambiguous periodic group center: dispersed across a projected lattice axis")
        anchor = np.angle(z)/(2*np.pi)
        shift = -np.rint(frac[:, active] - anchor)
        unwrapped = frac[:, active]+shift
        if np.any(np.ptp(unwrapped, axis=0) >= .5 - 1e-8):
            raise ValueError("Ambiguous periodic group center: fragments do not fit within half a projected cell")
        translations = np.zeros_like(frac)
        translations[:, active] = shift
        for ids, delta in zip(self.fragments, translations @ periodic.box):
            x[ids] += delta
        return x

    def center(self, whole, periodic, axis=None):
        return np.average(self.image(whole, periodic, axis), axis=0, weights=self.weights)


class BondGroup:
    def __init__(self, indices, bonds):
        self.indices = np.asarray(indices)
        adjacency = {i: [] for i in indices}
        for a, b in bonds:
            if a in adjacency and b in adjacency:
                adjacency[a].append(b)
                adjacency[b].append(a)
        seen = set()
        parents, children, roots = [], [], {}
        for root in indices:
            if root in seen:
                continue
            stack = [root]
            seen.add(root)
            roots[root] = root
            while stack:
                a = stack.pop()
                for b in adjacency[a]:
                    if b not in seen:
                        seen.add(b)
                        stack.append(b)
                        parents.append(a)
                        children.append(b)
                        roots[b] = root
        self.root_for_atom = np.asarray([roots[i] for i in indices], dtype=int)
        self.parents = np.asarray(parents, dtype=int)
        self.children = np.asarray(children, dtype=int)


def checked_indices(values, n, shape=None):
    array = np.asarray(values)
    if array.size == 0 or array.dtype.kind not in "iu" or np.any(array < 0) or np.any(array >= n):
        raise ValueError("Atom indices must be nonempty, zero-based integers in topology order")
    if np.unique(array).size != array.size or (shape is not None and array.shape[1:] != shape):
        raise ValueError("Duplicate atom indices or invalid mapping shape")
    return array
