"""Read committed states for status, trajectory merging and visualization."""
import csv
import json
from pathlib import Path
import re
import shlex
import shutil
import tempfile

import MDAnalysis as mda
from MDAnalysis.lib.mdamath import triclinic_box
import numpy as np

from .engines import dimensions_box, load_initial
from .geometry import MolecularSystem, State, minimum_image
from .io import (atomic_write, atom_indices, committed, digest, lock, read_json, save_topology,
                 validate_restart, write_json)


def managed(root):
    return (root/"run_metadata.json").is_file()


def status(root):
    if not managed(root):
        detail = legacy_lineage(root)
        return {"layout": "legacy", "recorded_selected_cycles": len(detail[2]),
                "completion": "unknown", "restart": "not verified"}
    meta, records = read_json(root/"run_metadata.json"), committed(root)
    cfg = meta["signature"]["configuration"]
    sel = cfg["selection"]
    vals = [r["metrics"]["selection"] for _, r in records]
    best = None
    if vals:
        from .selection import ranking
        ix = ranking(vals, sel["objective"], sel.get("target"), sel.get("period")).argmin()
        best = vals[ix]
    if records:
        restart = records[-1][0]/"selected_restart.npz"
        validate_restart(restart, records[-1][1]["restart_sha256"])
    else:
        restart = root/"initial/state.npz"
        validate_restart(restart, meta["initial_sha256"])
    return {"entry_point": meta["entry_point"], "engine": cfg["engine"]["type"], "selection": sel["type"],
            "completed_cycles": len(records), "planned_cycles": meta["planned_cycles"],
            "current_cv": vals[-1] if vals else meta["initial_metrics"]["selection"], "best_selected_cv": best,
            "aggregate_md_ps": records[-1][1]["aggregate_md_ps"] if records else 0, "restart": str(restart),
            "completion": "complete" if len(records) == meta["planned_cycles"] else "incomplete"}


def clean(root, dry_run):
    if not managed(root):
        raise ValueError("Legacy scratch ownership is unverified; no files can be safely cleaned")
    result = []
    with lock(root):
        records = dict((rec["cycle"], (directory, rec)) for directory, rec in committed(root))
        protected = [Path(x).resolve() for x in read_json(root/"run_metadata.json")["signature"]["input_sha256"]]
        for directory in (root/"scratch").iterdir():
            marker = directory/"scratch_committed.json"
            if directory.is_symlink() or not marker.is_file() or marker.is_symlink():
                continue
            rec = read_json(marker)
            pair = records.get(rec["cycle"])
            if pair is None or pair[1]["restart_sha256"] != rec["restart_sha256"]:
                continue
            validate_restart(pair[0]/"selected_restart.npz", rec["restart_sha256"])
            validate_restart(pair[0]/"selected_segment.npz", pair[1]["segment_sha256"])
            if any(path.is_relative_to(directory.resolve()) for path in protected):
                continue
            # Remove only engine artifacts known to be transient and backed by a commit.
            for folder in sorted(directory.glob("candidate-*")):
                if not folder.is_dir() or folder.is_symlink():
                    continue
                for name in ("parent.rst7", "final.rst7", "candidate.nc", "candidate.chk"):
                    path = folder/name
                    if not path.is_file() or path.is_symlink() or path.resolve() in protected:
                        continue
                    result.append(str(path))
                    if not dry_run:
                        path.unlink()
    return result


def legacy_lineage(root, initial=None):
    base = root
    if not (base/"sum-all.sh").exists():
        base = root.parent
    path = base/"sum-all.sh"
    if not path.exists():
        raise ValueError("No standardized metadata or legacy sum-all.sh lineage")
    lines = [shlex.split(line) for line in path.read_text().splitlines() if line.strip()]
    if not lines or len(lines[0]) != 2 or lines[0][0] != "parm":
        raise ValueError("Unsupported legacy topology record")
    top = (base/lines[0][1]).resolve()
    if initial is None:
        log = base/"run.dat"
        if log.is_file():
            for line in log.read_text().splitlines():
                try:
                    args = json.loads(line)["args"]
                except (ValueError, KeyError):
                    continue
                if args.get("crd") and args.get("dir") and ((base/args["dir"]).resolve() == root or root == base):
                    initial = (Path(args.get("loc", base))/args["crd"]).resolve()
                    break
    result = []
    for line in lines[1:]:
        if len(line) != 5 or line[0] != "trajin" or line[2] != "1" or line[4] != "1":
            raise ValueError("Cannot verify legacy selected prefixes")
        source = (base/line[1]).resolve()
        match = re.fullmatch(r"(?:md|qmmm)(\d+)_(\d+)", source.stem)
        if match is None or int(match[1])+1 != len(result)+1:
            raise ValueError("Legacy selected lineage is not contiguous")
        if root != base and not source.is_relative_to(root):
            raise ValueError("Legacy lineage refers to another run")
        result.append((source, int(line[3]), int(match[2])))
    return top, initial, result


def frames_legacy(root, initial_override):
    topology, initial, records = legacy_lineage(root, initial_override)
    if initial is None:
        raise ValueError("Legacy run has no verifiable initial path; use --initial")
    system = MolecularSystem(topology)
    state = load_initial(initial).validate(system.n)

    def generate():
        for cycle, (path, end, candidate) in enumerate(records, 1):
            if not path.is_file():
                raise ValueError(f"Missing legacy trajectory: {path}")
            source = mda.Universe(system.structure, str(path), format="NCDF")
            if end < 1 or end > source.trajectory.n_frames:
                raise ValueError(f"Invalid legacy selected frame in {path}")
            for i, ts in enumerate(source.trajectory[:end], 1):
                yield cycle, candidate, i, None, None, ts.positions.copy(), (
                    None if ts.dimensions is None else dimensions_box(ts.dimensions[:3], ts.dimensions[3:]))
    return system, state, np.arange(system.n), [], generate()


def frames_managed(root):
    meta = read_json(root/"run_metadata.json")
    cfg = meta["signature"]["configuration"]
    state_path = root/"initial/state.npz"
    validate_restart(state_path, meta["initial_sha256"])
    validate_restart(Path(meta["topology"]), meta["signature"]["input_sha256"][meta["topology"]])
    system = MolecularSystem(meta["topology"])
    initial = load_initial(state_path).validate(system.n)
    indices = np.asarray(meta["stored_atom_indices"])
    records = committed(root)

    def generate():
        path_time = 0.
        cadence = cfg["output"]["trajectory_interval_ps"]
        for directory, rec in records:
            file = directory/"selected_segment.npz"
            validate_restart(file, rec["segment_sha256"])
            validate_restart(directory/"selected_restart.npz", rec["restart_sha256"])
            with np.load(file) as archive:
                frames = archive["positions_A"]
                boxes = archive["boxes_A"] if "boxes_A" in archive else [None]*len(frames)
                if len(frames) != rec["frame"] or frames.shape[1:] != (len(indices), 3):
                    raise ValueError(f"Stored selected prefix does not match lineage: {directory}")
                end = load_initial(directory/"selected_restart.npz")
                if not np.array_equal(end.x[indices].astype(np.float32), frames[-1]):
                    raise ValueError(f"Stored selected endpoint does not match restart: {directory}")
                for frame, (x, box) in enumerate(zip(frames, boxes), 1):
                    path_time += cadence
                    yield rec["cycle"], rec["candidate"], frame, path_time, rec["aggregate_md_ps"], x, box
    return system, initial, indices, cfg["output"]["removable_ions"], generate()


def merge(root, strip_water=False, strip_ions=False, removable=None, initial=None):
    with lock(root):
        system, state, stored, configured_ions, frames = (frames_managed(root) if managed(root)
                                                          else frames_legacy(root, initial))
        retained = np.intersect1d(stored, atom_indices(system, strip_water, strip_ions,
                                                     removable if removable else configured_ions))
        if not len(retained):
            raise ValueError("Merge selection removed all stored atoms")
        local = np.searchsorted(stored, retained)
        group = system.group(stored)
        # Imaging uses the stored bonded graph and keeps each molecule whole.
        # Do not alter the full-system physical checkpoints.
        out = root/"analysis"
        out.mkdir(exist_ok=True)
        with tempfile.TemporaryDirectory(dir=out) as work:
            work = Path(work)
            subset_state = State(system.whole(state.x, state.box, group), state.v, state.box)
            save_topology(work/"merged_topology.pdb", system, retained, subset_state)
            u = mda.Universe(str(work/"merged_topology.pdb"))
            # DCD uniform spacing is nominal. Exact selected-path timing lives in CSV.
            cadence = (read_json(root/"run_metadata.json")["signature"]["configuration"]["output"]["trajectory_interval_ps"]
                       if managed(root) else 1.0)
            with mda.Writer(str(work/"merged.dcd"), len(retained), dt=cadence) as writer, (
                 work/"frame_metadata.csv").open("w", newline="") as stream:
                table = csv.writer(stream)
                table.writerow(("merged_frame", "cycle", "candidate", "candidate_frame",
                                "selected_path_ps", "aggregate_cycle_end_ps"))
                u.atoms.positions = subset_state.x[retained]
                u.dimensions = None if state.box is None else triclinic_box(*state.box)
                writer.write(u.atoms)
                table.writerow((0, 0, "", 0, 0, 0))
                workspace = np.zeros_like(state.x)
                roots = group.root_for_atom
                previous = subset_state.x[roots]
                local_retained = stored[local]
                for index, (cycle, candidate, frame, elapsed, cost, x, box) in enumerate(frames, 1):
                    workspace[stored] = x
                    whole = system.whole(workspace, box, group)
                    delta = whole[roots] - previous
                    whole[stored] += minimum_image(delta, box) - delta
                    previous = whole[roots]
                    u.atoms.positions = whole[local_retained]
                    u.dimensions = None if box is None else triclinic_box(*box)
                    writer.write(u.atoms)
                    table.writerow((index, cycle, candidate, frame, elapsed, cost))
            write_json(work/"merge_metadata.json", {"topology": "merged_topology.pdb", "trajectory": "merged.dcd",
                                                     "original_atom_indices": retained.tolist()})
            for file in work.iterdir():
                file.replace(out/file.name)
    return out/"merged.dcd"


def vmd(root):
    p = root/"analysis"
    with lock(root):
        info = read_json(p/"merge_metadata.json")
        for key in ("topology", "trajectory"):
            if not (p/info[key]).is_file():
                raise ValueError("Merged trajectory or compatible topology missing")
        def quote(path):
            value = str(path)
            return '"' + "".join("\\"+c if c in '\\"$[]' else c for c in value) + '"'
        top = quote(p/info["topology"])
        traj = quote(p/info["trajectory"])
        script = f"""mol new {top} type pdb waitfor all
animate delete beg 0 end 0 top
mol addfile {traj} type dcd waitfor all
mol modselect 0 top protein
mol modstyle 0 top NewCartoon
mol representation Licorice
mol selection {{not protein and not water and not ions}}
mol addrep top
"""
        atomic_write(root/"v.vmd", script)
    return root/"v.vmd"
