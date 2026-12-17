"""Registry, single-CV objectives, and selection modules."""
from dataclasses import dataclass
import json
import parmed
from importlib.metadata import version
import numpy as np
import MDAnalysis as mda

from .geometry import checked_indices, fit, PeriodicGroup
from .periodic import cell, cutoff_pairs, minimum_image
from .schema import Field, NUMBER, SELECTION

MODULES = {}
OBJECTIVES = ("minimize", "maximize", "target")
GROUP = Field(SELECTION, "MDAnalysis selection, AMBER mask, or zero-based atom indices")
CENTER = Field(str, "Group center", "mass", choices=("mass", "geometry"))


@dataclass(frozen=True)
class Module:
    cls: type
    description: str
    fields: dict
    units: str
    objectives: tuple
    dependencies: tuple = ()
    engines: tuple = ("openmm", "amber", "qmmm")


def register(name, description, fields, units, objectives=OBJECTIVES,
             dependencies=(), engines=("openmm", "amber", "qmmm")):
    def decorate(cls):
        if name in MODULES:
            raise ValueError(f"Already registered: {name}")
        MODULES[name] = Module(cls, description, fields, units, objectives, dependencies, engines)
        return cls
    return decorate


def ranking(values, objective, target=None, period=None):
    values = np.asarray(values)
    if not np.isfinite(values).all():
        raise FloatingPointError("Nonfinite selection score")
    if objective == "minimize":
        return values
    if objective == "maximize":
        return -values
    if objective != "target" or target is None:
        raise ValueError("Invalid selection objective or missing target")
    delta = values - target
    if period is not None:
        delta = (delta + period / 2) % period - period / 2
    return np.abs(delta)


class SelectionModule:
    def __init__(self, system, config):
        self.system = system
        self.cfg = config
        self.prepare()

    def prepare(self):
        pass

    def begin_cycle(self, parent):
        pass

    def begin_candidate(self):
        pass

    def initial(self, state):
        return self.evaluate(state)

    def checkpoint(self):
        return {}

    def restore(self, record):
        pass

    def commit(self, state):
        pass


@register("distance", "Distance between two group centers", {
    "group1": GROUP, "group2": GROUP, "center1": CENTER, "center2": CENTER,
    "periodic": Field(bool, "Reconstruct bonded molecules and minimum-image centers", True)
}, "A")
class Distance(SelectionModule):
    def prepare(self):
        self.a, self.b = (self.system.select(self.cfg[key]) for key in ("group1", "group2"))
        self.groups = [PeriodicGroup(self.system, ids, self.cfg[f"center{i}"])
                       for i, ids in enumerate((self.a,self.b), 1)]

    def evaluate(self, state):
        box = state.box if self.cfg["periodic"] else None
        x = self.system.whole(state.x, box) if box is not None else state.x
        a, b = (group.center(x, cell(box) if box is not None else None) for group in self.groups)
        return np.linalg.norm(minimum_image(a - b, box))


@register("rmsd", "Reference RMSD following the specified alignment", {
    "group": GROUP, "reference": Field(str, "Reference structure with coordinates", path=True),
    "reference_group": Field(SELECTION, "Reference score selection. Defaults to group", None),
    "alignment": Field(SELECTION, "Mobile fit selection. Defaults to group", None),
    "reference_alignment": Field(SELECTION, "Explicit reference fit selection", None),
    "periodic": Field(bool, "Make bonded molecules whole and unwrap scored group near alignment group", True),
    "fit": Field(bool, "Perform an unweighted rigid-body fit", True)
}, "A")
class RMSD(SelectionModule):
    def prepare(self):
        c, s = self.cfg, self.system
        u = mda.Universe(c["reference"])
        self.a = s.select(c["group"])
        group = c["reference_group"] if c["reference_group"] is not None else c["group"]
        reference_structure = None
        def select_reference(expression):
            nonlocal reference_structure
            if isinstance(expression, str) and expression.startswith((":", "@", "!")):
                if reference_structure is None:
                    reference_structure = parmed.load_file(c["reference"])
                mask = parmed.amber.mask.AmberMask(reference_structure, expression).Selection()
                return checked_indices(np.flatnonzero(mask), len(u.atoms))
            return s.select(expression, u)
        self.b = select_reference(group)
        self.ref = u.atoms.positions.astype(float)
        self.align_a = self.a if c["alignment"] is None else s.select(c["alignment"])
        align_b = c["reference_alignment"]
        if align_b is None:
            align_b = c["alignment"] if c["alignment"] is not None else group
        self.align_b = select_reference(align_b)
        for a, b in ((self.a, self.b), (self.align_a, self.align_b)):
            if len(a) != len(b) or not np.array_equal(s.universe.atoms[a].names, u.atoms[b].names):
                raise ValueError("RMSD atom correspondence does not match reference atom names/order")

    def evaluate(self, state):
        box = state.box if self.cfg["periodic"] else None
        x = self.system.whole(state.x, box) if box is not None else state.x
        scored = x[self.a]
        if box is not None and not np.intersect1d(self.a, self.align_a).size:
            delta = scored.mean(0) - x[self.align_a].mean(0)
            scored = scored + minimum_image(delta, box) - delta
        if self.cfg["fit"]:
            r, t = fit(x[self.align_a], self.ref[self.align_b])
            scored = scored @ r + t
        return np.sqrt(np.mean(np.sum((scored - self.ref[self.b]) ** 2, axis=1)))


@register("contact", "Count unique unordered non-self pairs within a hard cutoff", {
    "group1": GROUP, "group2": GROUP, "cutoff_A": Field(NUMBER, "Hard distance cutoff", 4.5, "A", lower=0.001),
    "pairs": Field(str, "Counting convention", "atom", choices=("atom", "residue")),
    "periodic": Field(bool, "Apply periodic minimum-image distances", True)
}, "count")
class Contact(SelectionModule):
    def prepare(self):
        self.a, self.b = (self.system.select(self.cfg[key]) for key in ("group1", "group2"))

    def evaluate(self, state):
        box = state.box if self.cfg["periodic"] else None
        rows, cols = cutoff_pairs(state.x[self.a], state.x[self.b], self.cfg["cutoff_A"], box)
        a, b = self.a[rows], self.b[cols]
        if self.cfg["pairs"] == "residue":
            a, b = self.system.residues[a], self.system.residues[b]
        mask = a != b
        return len(np.unique(np.sort(np.column_stack((a[mask], b[mask])), axis=1), axis=0))


@register("rg", "Radius of gyration about the weighted center", {
    "group": GROUP, "center": CENTER,
    "periodic": Field(bool, "Reconstruct bonded molecules", True)
}, "A")
class Radius(SelectionModule):
    def prepare(self):
        self.ids = self.system.select(self.cfg["group"])
        self.group = PeriodicGroup(self.system, self.ids, self.cfg["center"])

    def evaluate(self, state):
        box = state.box if self.cfg["periodic"] else None
        x = self.system.whole(state.x, box)
        atoms = self.group.image(x, cell(box) if box is not None else None)
        center = np.average(atoms, axis=0, weights=self.group.weights)
        return np.sqrt(np.average(np.sum((atoms - center) ** 2, axis=1), weights=self.group.weights))


SASA_RADII = {1: 1.20, 6: 1.70, 7: 1.55, 8: 1.52, 9: 1.47, 11: 2.27, 12: 1.73,
                 15: 1.80, 16: 1.80, 17: 1.75, 19: 2.75, 20: 2.31, 25: 1.97, 26: 1.94,
                 27: 1.92, 28: 1.63, 29: 1.40, 30: 1.39, 34: 1.90, 35: 1.85, 53: 1.98}


@register("sasa", "Shrake–Rupley surface area for selected atoms, with surroundings as occluders", {
    "group": GROUP, "occluders": Field(SELECTION, "Solute-only by default; explicit selection may include water", None),
    "probe_radius_A": Field(NUMBER, "Solvent probe radius", 1.4, "A", lower=0.001),
    "sphere_points": Field(int, "Fibonacci sphere resolution", 240, lower=12),
    "periodic": Field(bool, "Include neighboring periodic images", True)
}, "A^2")
class SASA(SelectionModule):
    def prepare(self):
        self.ids = self.system.select(self.cfg["group"])
        from .io import WATER
        if self.cfg["occluders"] is None:
            water = [a.residue.name.upper() in WATER for a in self.system.structure.atoms]
            self.occluders = np.flatnonzero(~np.asarray(water))
        else:
            self.occluders = self.system.select(self.cfg["occluders"])
        self.occluders = np.union1d(self.ids, self.occluders)
        self.radii = np.zeros(self.system.n)
        for i in np.union1d(self.ids, self.occluders):
            z = self.system.structure.atoms[i].atomic_number
            if z not in SASA_RADII:
                raise ValueError(f"Missing SASA radius for atomic number {z}, atom {i}")
            self.radii[i] = SASA_RADII[z] + self.cfg["probe_radius_A"]
        n = self.cfg["sphere_points"]
        z = 1 - (2 * np.arange(n) + 1) / n
        angle = np.pi * (3 - np.sqrt(5)) * np.arange(n)
        radial = np.sqrt(1 - z * z)
        self.sphere = np.column_stack((radial * np.cos(angle), radial * np.sin(angle), z))

    def evaluate(self, state):
        box = state.box if self.cfg["periodic"] else None
        cutoff = self.radii[self.ids].max()+self.radii[self.occluders].max()
        if box is not None and cutoff >= cell(box).shortest / 2:
            raise ValueError("SASA periodic cell too small for unique overlapping sphere images")
        rows, cols = cutoff_pairs(state.x[self.ids], state.x[self.occluders], cutoff, box)
        neighbors = {}
        for a, b in zip(rows, cols):
            if self.ids[a] != self.occluders[b]:
                neighbors.setdefault(self.ids[a], []).append(self.occluders[b])
        area = 0.0
        for i in self.ids:
            ids = neighbors.get(i, [])
            visible = np.ones(len(self.sphere), dtype=bool)
            if len(ids):
                delta = minimum_image(state.x[ids] - state.x[i], box)
                d2 = np.sum((self.sphere[:, None, :] * self.radii[i] - delta) ** 2, axis=-1)
                visible = ~(d2 < self.radii[ids] ** 2).any(axis=1)
            area += 4 * np.pi * self.radii[i] ** 2 * visible.mean()
        return area


@register("signed_distance", "Continuous signed displacement along a fixed Cartesian axis", {
    "group": GROUP, "reference": Field(SELECTION, "Reference atom group", None),
    "reference_point_A": Field(list, "Fixed Cartesian reference instead of an atom group", None, "A"),
    "axis": Field(list, "Nonzero Cartesian direction", [0., 0., 1.]),
    "center": CENTER, "periodic": Field(bool, "Unwrap relative to each branch's previous frame", True)
}, "A")
class SignedDistance(SelectionModule):
    def prepare(self):
        self.ids = self.system.select(self.cfg["group"])
        group, point = self.cfg["reference"], self.cfg["reference_point_A"]
        if (group is None) == (point is None):
            raise ValueError("Provide exactly one signed-distance reference group or point")
        self.ref = self.system.select(group) if group is not None else None
        self.point = self.vector(point) if point is not None else None
        self.axis = self.vector(self.cfg["axis"])
        norm = np.linalg.norm(self.axis)
        if norm == 0:
            raise ValueError("Signed-distance axis cannot be zero")
        self.axis /= norm
        self.group_center = PeriodicGroup(self.system, self.ids, self.cfg["center"])
        self.ref_center = PeriodicGroup(self.system, self.ref, self.cfg["center"]) if self.ref is not None else None
        self.parent_values = self.previous = None

    @staticmethod
    def vector(value):
        vector = np.asarray(value, float)
        if vector.shape != (3,) or not np.isfinite(vector).all():
            raise ValueError("Expected finite Cartesian triple")
        return vector

    def begin_cycle(self, parent):
        if self.parent_values is None:
            self.evaluate(parent)
            self.parent_values = self.previous

    def begin_candidate(self):
        self.previous = self.parent_values

    def evaluate(self, state):
        box = state.box if self.cfg["periodic"] else None
        periodic = cell(box) if box is not None else None
        whole = self.system.whole(state.x, box)
        ref = self.point if self.ref is None else self.ref_center.center(whole, periodic, self.axis)
        target = self.group_center.center(whole, periodic, self.axis)
        if periodic is None:
            self.previous = (ref, target)
            return (target-ref) @ self.axis
        projected = periodic.box @ self.axis
        active = np.flatnonzero(np.abs(projected)>1e-8)
        if len(active) == 1:
            # Membrane normal can be a reciprocal direction even in a tilted box.
            # Transverse wrapping must not move the sheet branch.
            dim = active[0]
            period = abs(projected[dim])
            r, y = ref @ self.axis, target @ self.axis
            if self.previous is None:
                y -= period * np.rint((y-r)/period)
            else:
                r -= period * np.rint((r-self.previous[0] @ self.axis)/period)
                y -= period * np.rint((y-self.previous[1] @ self.axis)/period)
            self.previous = (self.axis*r, self.axis*y)
            return y-r
        if self.previous is None:
            target = ref + periodic.image(target - ref)
        else:
            ref = self.previous[0] + periodic.image(ref - self.previous[0])
            target = self.previous[1] + periodic.image(target - self.previous[1])
        self.previous = (ref, target)
        return (target-ref) @ self.axis

    def checkpoint(self):
        return {"reference_A": self.previous[0].tolist(), "target_A": self.previous[1].tolist()}

    def restore(self, record):
        if "delta_A" in record:
            raise ValueError("Legacy signed-distance state lacks the unwrapped membrane reference; start a separate 2.0.0 run")
        self.parent_values = self.previous = (self.vector(record["reference_A"]), self.vector(record["target_A"]))

    def commit(self, state):
        self.restore(state)


@register("fm", "Parent-relative Cartesian FM projection, ranked largest first", {
    "checkpoint": Field(str, "Trusted FM-Guidance checkpoint", path=True),
    "ligand": Field(str, "Ligand SDF with one chemical structure", path=True),
    "protein_selection": Field(SELECTION, "Complete protein chains from the MD topology", "protein"),
    "ligand_selection": Field(SELECTION, "Exactly one complete ligand residue from the MD topology", "resname LIG"),
    "mapping": Field(str, "Explicit topology-index mapping JSON", None, path=True, advanced=True),
    "protein": Field(str, "Explicit receptor PDB used with an explicit mapping", None, path=True, advanced=True),
    "embeddings": Field(str, "Trusted precomputed per-chain ESM tensors, in receptor chain order", None, path=True, advanced=True),
    "esm_weights": Field(str, "Local ESM model weights", None, path=True, advanced=True),
    "esm_cache": Field(str, "Local sequence-keyed ESM embedding cache directory", None, advanced=True),
    "graph": Field(str, "Trusted static receptor graph cache", None, path=True, advanced=True),
    "graph_ligand": Field(str, "Trusted ligand graph cache", None, path=True, advanced=True),
    "device": Field(str, "FM-Guidance device", "cpu"),
    "weights": Field(str, "Checkpoint weights", None, choices=("ema", "raw"))
}, "A", ("maximize",), ("fm_guidance",), ("openmm",))
class FMProjection(SelectionModule):
    def prepare(self):
        from fm_guidance import GuidanceModel
        from .io import digest

        from .fm_prepare import automatic, infer_weights, resources
        c, s = self.cfg, self.system
        weights = c.get("weights") or infer_weights(c["checkpoint"])
        self.model = GuidanceModel.from_checkpoint(c["checkpoint"], device=c["device"], weights=weights)
        cache_info = {}
        if c.get("graph") or c.get("protein"):
            with open(c["mapping"], encoding="utf-8") as stream:
                m = json.load(stream)
            kwargs = {"graph":c.get("graph"), "graph_ligand":c.get("graph_ligand")}
            if not c.get("graph"):
                embeddings, esm_weights = resources(c)
                kwargs.update(protein=c["protein"],esm_cache=str(embeddings),
                              esm_weights=str(esm_weights) if esm_weights else None)
                if c.get("embeddings"):
                    import torch
                    arrays=torch.load(c["embeddings"],map_location="cpu",weights_only=True)
                    kwargs["embeddings"]=[arrays] if torch.is_tensor(arrays) else arrays
            self.prepared = self.model.prepare_system(ligand=c["ligand"],
                protein_indices=m["protein_indices"],ligand_indices=m["ligand_heavy_indices"], **kwargs)
        else:
            m,self.prepared, metadata,hit = automatic(s,c,self.model)
            cache_info = {"fm_preparation_metadata":str(metadata),
                          "fm_preparation_sha256":digest(metadata)}
            self.cache_hit = hit
        if m.get("topology_sha256") and m["topology_sha256"] != digest(s.path):
            raise ValueError("FM atom map topology checksum does not match")
        self.protein = checked_indices(m["protein_indices"], s.n, (3,))
        self.backbone = checked_indices(m["protein_backbone_indices"], s.n)
        self.heavy = checked_indices(m["ligand_heavy_indices"], s.n)
        ligand = checked_indices(m["ligand_all_indices"], s.n)
        chains = [checked_indices(ids, s.n) for ids in m["protein_chain_atom_indices"]]
        protein_ids = np.concatenate(chains)
        if (len(set(protein_ids)) != len(protein_ids) or set(ligand) & set(protein_ids)
                or not set(self.heavy) <= set(ligand) or not set(self.protein.flat) <= set(protein_ids)
                or not set(self.backbone) <= set(protein_ids) or len(self.backbone) < 3):
            raise ValueError("Inconsistent FM protein, ligand, or alignment map")
        names = self.system.universe.atoms[self.protein.ravel()].names.reshape(-1, 3)
        protein_residues = s.residues[self.protein]
        if (not np.all(names == np.array(["N", "CA", "C"]))
                or not np.all(protein_residues == protein_residues[:, :1])):
            raise ValueError("FM protein map must follow N, CA, C within each residue")
        self.groups = [s.group(ids) for ids in chains + [ligand]]
        actual = [s.structure.atoms[i].atomic_number for i in self.heavy]
        from rdkit import Chem
        molecule = Chem.SDMolSupplier(c["ligand"], removeHs=True)[0]
        if molecule is None:
            raise ValueError("Invalid ligand SDF")
        expected = [atom.GetAtomicNum() for atom in molecule.GetAtoms()]
        if expected != actual or np.any(np.asarray(actual) <= 1):
            raise ValueError("FM heavy-atom element/order mapping disagrees with model molecule")
        order = {atom: index for index, atom in enumerate(self.heavy)}
        actual_bonds = {tuple(sorted((order[a], order[b]))) for a, b in s.bonds if a in order and b in order}
        expected_bonds = {tuple(sorted((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())))
                          for bond in molecule.GetBonds()}
        if actual_bonds != expected_bonds:
            raise ValueError("FM heavy-atom bond graph disagrees with the simulation atom map")
        if (not np.array_equal(self.prepared.protein_indices,self.protein) or
                not np.array_equal(self.prepared.ligand_indices,self.heavy)):
            raise ValueError("FM-Guidance returned incompatible atom indices")
        if any(tuple(sorted(pair)) not in expected_bonds for pair in self.prepared.torsion_edges):
            raise ValueError("FM torsion edge is inconsistent with ligand topology")
        self.provenance = {"fm_guidance_version": version("FM-Guidance"), "fm_weights":weights,
                           "checkpoint_sha256": digest(c["checkpoint"]), "flow_time": 0.0, **cache_info}
        self.mapping = m

    def reconstruct(self, state):
        x = state.x.copy()
        for group in self.groups:
            x = self.system.whole(x, state.box, group)
        return x

    def begin_cycle(self, parent):
        self.parent = self.reconstruct(parent)
        result = self.model.predict(self.prepared, self.parent, self.parent, flow_time=0.0)
        if result.near_zero:
            raise FloatingPointError("Near-zero FM guidance field; cycle not committed")
        self.velocity = np.asarray(result.atomic_velocity, dtype=np.float64)
        self.scale = np.sqrt(len(self.heavy)) * np.linalg.norm(self.velocity)

    def initial(self, state):
        return None

    def displacement(self, state):
        x = self.reconstruct(state)
        for group in self.groups:
            ids = group.indices
            delta = x[ids].mean(0) - self.parent[ids].mean(0)
            x[ids] += minimum_image(delta, state.box) - delta
        r, t = fit(x[self.backbone], self.parent[self.backbone])
        return x[self.heavy] @ r + t - self.parent[self.heavy]

    def evaluate(self, state):
        return np.sum(self.velocity * self.displacement(state)) / self.scale
