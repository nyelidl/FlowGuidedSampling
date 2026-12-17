"""Exact nearest lattice images for supported three-dimensional cells."""
from functools import lru_cache
from itertools import product

import numpy as np
from scipy.spatial import cKDTree


def reduce_basis(box):
    """Integer row operations with LLL reduction, preserving the lattice."""
    basis = box.copy()
    k = 1
    for _ in range(100):
        if k == 3:
            return basis
        for j in range(k-1, -1, -1):
            q, r = np.linalg.qr(basis.T)
            basis[k] -= np.rint(r[j, k] / r[j, j]) * basis[j]
        _, r = np.linalg.qr(basis.T)
        if r[k, k]**2 >= .75*r[k-1, k-1]**2 - r[k-1, k]**2:
            k += 1
        else:
            basis[[k, k-1]] = basis[[k-1, k]]
            k = max(1, k-1)
    raise ValueError("Could not reduce the periodic lattice")


class Periodic:
    def __init__(self, box):
        self.box = np.asarray(box, dtype=float).reshape(3, 3)
        lengths = np.linalg.norm(self.box, axis=1)
        if (not np.isfinite(self.box).all() or np.any(lengths == 0)
                or np.linalg.det(self.box) <= 0 or np.linalg.cond(self.box) > 1e6):
            raise ValueError("Invalid, left-handed or ill-conditioned periodic box")
        self.inverse = np.linalg.inv(self.box)
        self.orthogonal = np.max(np.abs(self.box @ self.box.T /
                             np.outer(lengths, lengths) - np.eye(3))) < 1e-13
        self.basis = self.box if self.orthogonal else reduce_basis(self.box)
        self.inv_basis = np.linalg.inv(self.basis)
        self.sigma_min = np.linalg.svd(self.basis, compute_uv=False)[-1]
        self.shortest = float(lengths.min())
        self.offsets = ()
        if not self.orthogonal:
            # The rounded fractional point is a valid first image. Its maximum
            # possible length is attained on a corner of the unit parallelepiped.
            bound = np.linalg.norm(np.array(list(product((-.5, .5), repeat=3))) @ self.basis, axis=1).max()
            extents = np.floor(bound*np.linalg.norm(self.inv_basis, axis=0) + .5 + 1e-12).astype(int)
            if np.prod(2*extents + 1) > 4096:
                raise ValueError("Periodic box exceeds the supported exact-image search bound")
            choices = list(product(*(range(-n, n+1) for n in extents)))
            self.offsets = np.array([(0,0,0), *(d for d in choices if any(d))]) @ self.basis
            self.offset_norm2 = np.einsum("ij,ij->i", self.offsets, self.offsets)
            # Search every lattice vector that could be shorter than a basis vector.
            shortest_bounds = np.floor(np.linalg.norm(self.basis, axis=1).min() *
                                       np.linalg.norm(self.inv_basis, axis=0) + 1e-12).astype(int)
            if np.prod(2*shortest_bounds + 1) > 4096:
                raise ValueError("Periodic box exceeds the supported shortest-vector search bound")
            vectors = [d for d in product(*(range(-n,n+1) for n in shortest_bounds)) if any(d)]
            self.shortest = float(np.linalg.norm(np.asarray(vectors) @ self.basis, axis=1).min())

    def image(self, delta):
        array = np.asarray(delta, float)
        frac = array.reshape(-1, 3) @ self.inv_basis
        nearest = (frac - np.rint(frac)) @ self.basis
        if self.orthogonal or not nearest.size:
            return nearest.reshape(array.shape)
        # Compare squared lengths through their difference from the rounded image.
        # Chunk the matrix so strongly skewed supported cells remain memory bounded.
        chunk = max(1, 131072 // len(self.offsets))
        for i in range(0,len(nearest),chunk):
            view = nearest[i:i+chunk]
            improvement = 2*(view @ self.offsets.T) - self.offset_norm2
            view -= self.offsets[np.argmax(improvement, axis=1)]
        return nearest.reshape(array.shape)

    def pairs(self, left, right, cutoff):
        # A fractional torus query cannot miss a true neighbor because sigma_min
        # bounds Cartesian length below. Cartesian scoring then uses exact images.
        if self.orthogonal:
            lengths = np.linalg.norm(self.box, axis=1)
            lx = np.mod((left @ self.inverse) * lengths, lengths)
            rx = np.mod((right @ self.inverse) * lengths, lengths)
            li, ri = _neighbors(lx, rx, cutoff + 1e-12, boxsize=lengths)
        else:
            lx = np.mod(left @ self.inv_basis, 1.)
            rx = np.mod(right @ self.inv_basis, 1.)
            li, ri = _neighbors(lx, rx, cutoff/self.sigma_min + 1e-12, boxsize=1.)
        d = self.image(right[ri] - left[li])
        mask = np.einsum("ij,ij->i", d, d) <= cutoff**2
        return li[mask], ri[mask]


@lru_cache(maxsize=64)
def _cell(values):
    return Periodic(np.array(values).reshape(3, 3))


def cell(box):
    if isinstance(box, Periodic):
        return box
    array = np.asarray(box)
    if array.shape != (3, 3):
        raise ValueError("Expected a 3×3 periodic box")
    return _cell(tuple(array.ravel()))


def minimum_image(delta, box):
    return np.asarray(delta) if box is None else cell(box).image(delta)


def _neighbors(left, right, radius, boxsize=None):
    indices = cKDTree(left, boxsize=boxsize).sparse_distance_matrix(
        cKDTree(right, boxsize=boxsize), radius, output_type="coo_matrix")
    return indices.row, indices.col


def cutoff_pairs(left, right, cutoff, box):
    if box is None:
        return _neighbors(left, right, cutoff)
    return cell(box).pairs(left, right, cutoff)
