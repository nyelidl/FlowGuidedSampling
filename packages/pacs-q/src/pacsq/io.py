"""Commit storage, locking, trajectory mappings, and artifact checksums."""
import contextlib
import fcntl
import hashlib
import json
import os
from pathlib import Path
from tempfile import NamedTemporaryFile

import numpy as np

from .geometry import State

WATER = {"WAT", "HOH", "TIP3", "TIP3P", "TIP4P", "SPC", "SPCE", "SOL", "OPC", "OPC3"}
BULK_ION_ELEMENTS = {3, 9, 11, 17, 19, 35, 37, 53, 55}


def digest(path):
    with Path(path).open("rb") as stream:
        if hasattr(hashlib, "file_digest"):
            return hashlib.file_digest(stream, "sha256").hexdigest()
        h = hashlib.sha256()
        for chunk in iter(lambda: stream.read(1024*1024), b""):
            h.update(chunk)
        return h.hexdigest()


def atomic_write(path, text):
    with NamedTemporaryFile(dir=path.parent, mode="w", encoding="utf-8", delete=False) as stream:
        temp = Path(stream.name)
        stream.write(text)
        stream.flush()
        os.fsync(stream.fileno())
    os.replace(temp, path)


def write_json(path, data):
    atomic_write(path, json.dumps(data, indent=2, allow_nan=False) + "\n")


def read_json(path):
    return json.loads(path.read_text())


def sync_directory(path):
    fd = os.open(path, os.O_RDONLY | os.O_DIRECTORY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


@contextlib.contextmanager
def lock(root):
    with (root/".lock").open("a") as stream:
        try:
            fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise RuntimeError(f"Run directory is in use: {root}") from exc
        yield


def save_state(path, state):
    data = {"positions_A": state.x}
    if state.v is not None:
        data["velocities_A_ps"] = state.v
    if state.box is not None:
        data["box_A"] = state.box
    np.savez_compressed(path, **data)


def atom_indices(system, strip_water, strip_ions, removable):
    residues = system.structure.residues
    if not all(isinstance(item, str) and item for item in removable):
        raise ValueError("Removable ion names must be nonempty strings")
    allowed = {item.upper() for item in removable}
    excluded = set()
    if strip_ions and not allowed:
        raise ValueError("Ion stripping requires an explicit removable_ions list")
    for residue in residues:
        name = residue.name.upper()
        if strip_water and name in WATER:
            excluded.update(a.idx for a in residue.atoms)
        if strip_ions and name in allowed:
            if (len(residue.atoms) != 1 or residue.atoms[0].atomic_number not in BULK_ION_ELEMENTS
                    or residue.atoms[0].bond_partners):
                raise ValueError(f"Removable ion {name} is not an unbonded supported bulk ion")
            excluded.add(residue.atoms[0].idx)
    ids = np.asarray([i for i in range(system.n) if i not in excluded], dtype=int)
    if not len(ids):
        raise ValueError("Storage selection would remove all atoms")
    return ids


def save_topology(path, system, indices, state):
    import parmed
    mask = np.zeros(system.n, dtype=bool)
    mask[indices] = True
    structure = system.structure[mask.tolist()]
    structure.coordinates = state.x[indices]
    if state.box is not None:
        lengths, angles = parmed.geometry.box_vectors_to_lengths_and_angles(*state.box)
        structure.box = np.r_[lengths.value_in_unit(parmed.unit.angstrom), angles.value_in_unit(parmed.unit.degree)]
    else:
        structure.box = None
    structure.save(str(path), overwrite=True, renumber=False)


def committed(root):
    cycles = root/"cycles"
    if not cycles.is_dir():
        return []
    records = []
    for directory in sorted(d for d in cycles.iterdir() if d.name.isdigit()):
        record = read_json(directory/"cycle.json")
        if directory.name != f"{len(records)+1:06d}" or record["cycle"] != len(records)+1:
            raise RuntimeError("Noncontiguous committed lineage")
        if record["parent_cycle"] != record["cycle"] - 1:
            raise RuntimeError("Invalid recorded parent cycle")
        previous = records[-1][1]["restart_sha256"] if records else read_json(root/"run_metadata.json")["initial_sha256"]
        if record["parent_sha256"] != previous:
            raise RuntimeError("Committed cycle parent checksum disagrees with lineage")
        if not (directory/"selected_restart.npz").is_file():
            raise RuntimeError(f"Committed restart is missing: {directory}")
        records.append((directory, record))
    return records


def validate_restart(path, expected):
    if digest(path) != expected:
        raise RuntimeError(f"Restart checksum mismatch: {path}")
