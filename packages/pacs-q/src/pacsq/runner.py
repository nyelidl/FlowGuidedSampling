"""Shared candidate loop and transactional selected-path persistence."""
import csv
import hashlib
import os
from pathlib import Path
import shutil
import tempfile
import time

import numpy as np
import yaml

from . import __version__
from .engines import ENGINES, load_initial
from .geometry import MolecularSystem
from .io import (atomic_write, atom_indices, committed, digest, lock, read_json, save_state,
                 save_topology, sync_directory, validate_restart, write_json)
from .selection import MODULES, ranking


def setup(cfg):
    system = MolecularSystem(cfg["system"]["topology"])
    initial = load_initial(cfg["system"]["coordinates"]).validate(system.n)
    system.initial,system.initial_path = initial, cfg["system"]["coordinates"]
    system.fm_cache=Path(cfg["output"]["directory"])/"fm_cache"
    engine_name = cfg["engine"]["type"]
    engine = ENGINES[engine_name].cls(cfg, system, initial)
    indices = atom_indices(system, cfg["output"]["strip_water"], cfg["output"]["strip_ions"],
                           cfg["output"]["removable_ions"])
    create = lambda spec: MODULES[spec["type"]].cls(system, spec)
    return system, initial, engine, indices, create(cfg["selection"]), {
        label: create(spec) for label, spec in cfg["observables"].items()
    }


def seed_for(cfg, cycle, candidate):
    seed = cfg["engine"]["random_seed"]
    s = cfg["sampling"]
    if s["seed_protocol"] == "manuscript" and cycle > 0:
        data = f"{s['system_id']}|{s['replica']}|{cycle-1}|{candidate}|{seed}".encode()
        return 1 + int.from_bytes(hashlib.sha256(data).digest()[:4], "big") % 2147483646
    data = f"PaCS-Q|{seed}|{cycle}|{candidate}".encode()
    return 1 + int.from_bytes(hashlib.sha256(data).digest()[:8], "big") % 2147483646


def initial_metrics(state, selection, observables):
    init = selection.initial(state)
    return {"selection": None if init is None else float(init),
            **{name: float(strategy.initial(state)) for name, strategy in observables.items()}}


def progress(root, initial, records, columns):
    def row(cycle, time, metrics):
        return " ".join([str(cycle), f"{time:.12g}"] + [
            "nan" if metrics[key] is None else f"{metrics[key]:.15g}" for key in columns
        ])
    lines = ["# Cycle Aggregate_MD_ps " + " ".join(columns.values()), row(0, 0, initial)]
    lines.extend(row(record["cycle"], record["aggregate_md_ps"], record["metrics"])
                 for _, record in records)
    atomic_write(root/"progress.dat", "\n".join(lines) + "\n")


def signature(cfg):
    stable = {**cfg, "sampling": {k: v for k, v in cfg["sampling"].items() if k != "cycles"}}
    stable["observables"] = list(stable["observables"].items())
    sections = [(cfg["system"], ("topology", "coordinates"))]
    if "md_input" in cfg["engine"]:
        sections.append((cfg["engine"], tuple(k for k in ("md_input", "orca_template") if k in cfg["engine"])))
    for spec in (cfg["selection"], *cfg["observables"].values()):
        sections.append((spec, [k for k, f in MODULES[spec["type"]].fields.items() if f.path]))
    assets = {section[key]: digest(section[key]) for section, keys in sections for key in keys if section[key]}
    assets.update({name: digest(name) for name in cfg["engine"].get("auxiliary_inputs", [])})
    # Lists survive the JSON round trip without tuple/list comparison differences.
    stable["observables"] = [[key, value] for key, value in stable["observables"]]
    return {"configuration": stable, "input_sha256": assets}


def run(cfg, entry_point="pacs_q_md", resume=False, additional=None):
    root = Path(cfg["output"]["directory"])
    root.mkdir(parents=True, exist_ok=True)
    with lock(root):
        path = root/"run_metadata.json"
        exists = path.is_file()
        if exists != resume:
            raise ValueError("Existing run requires --resume or --rerun" if exists else "No standardized run to resume")
        allowed = {".lock", "fm_cache"} if cfg["selection"]["type"] == "fm" else {".lock"}
        if not exists and any(p.name not in allowed for p in root.iterdir()):
            raise ValueError("Refusing to initialize in a nonempty output directory")
        fingerprints = signature(cfg)
        if exists:
            meta = read_json(path)
            if meta.get("version") != __version__:
                raise ValueError("This run uses a historical release. Resume with the original executable or use a new output directory.")
            if meta["signature"] != fingerprints or meta["entry_point"] != entry_point:
                raise ValueError("Run configuration, entry point or input checksums changed")
            records = committed(root)
            horizon = cfg["sampling"]["cycles"] if additional is None else len(records) + additional
            if horizon < meta["planned_cycles"]:
                raise ValueError("Cannot shorten an existing run's planned cycle horizon")
            validate_restart(root/"initial/state.npz", meta["initial_sha256"])
        system, initial, engine, indices, selection, observables = setup(cfg)
        if exists and meta.get("fm_preparation_sha256") != getattr(selection,"provenance",{}).get("fm_preparation_sha256"):
            raise ValueError("FM preparation cache inputs changed since the run was committed")
        columns = {"selection": cfg["selection"]["type"] + "_" + MODULES[cfg["selection"]["type"]].units.replace("^", "")}
        columns.update({key: key+"_"+MODULES[spec["type"]].units.replace("^", "")
                        for key, spec in cfg["observables"].items()})
        if not exists:
            horizon = cfg["sampling"]["cycles"]
            (root/"cycles").mkdir()
            (root/"scratch").mkdir()
            (root/"initial").mkdir()
            initial = engine.initial(initial, seed_for(cfg, 0, 0)).validate(system.n)
            save_state(root/"initial/state.npz", initial)
            save_topology(root/"initial/stored.pdb", system, indices, initial)
            initial_values = initial_metrics(initial, selection, observables)
            selection_initial_state = selection.checkpoint()
            selection.commit(selection_initial_state)
            meta = {"version": __version__, "entry_point": entry_point, "signature": fingerprints,
                    "planned_cycles": horizon, "initial_sha256": digest(root/"initial/state.npz"),
                    "initial_metrics": initial_values, "initial_selection_state": selection_initial_state,
                    "stored_atom_indices": indices.tolist(), "n_atoms": system.n, "columns": columns,
                    "topology": cfg["system"]["topology"], "stored_topology": "initial/stored.pdb",
                    **getattr(selection, "provenance", {})}
            records = []
        else:
            meta["planned_cycles"] = horizon
            selection.restore(records[-1][1]["selection_state"] if records else meta["initial_selection_state"])
            initial = load_initial(root/"initial/state.npz").validate(system.n)
        if records:
            last_path, last = records[-1]
            path_restart = last_path/"selected_restart.npz"
            validate_restart(path_restart, last["restart_sha256"])
            parent = load_initial(path_restart).validate(system.n)
        else:
            parent = initial
        cfg["sampling"]["cycles"] = horizon
        atomic_write(root/"resolved_config.yaml", yaml.safe_dump(cfg, sort_keys=False))
        write_json(path, meta)
        progress(root, meta["initial_metrics"], records, meta["columns"])

        for cycle in range(len(records)+1, horizon+1):
            candidate_attempt = Path(tempfile.mkdtemp(prefix=f"cycle-{cycle:06d}-", dir=root/"scratch"))
            try:
                started = time.perf_counter()
                selection.begin_cycle(parent)
                guidance_seconds = time.perf_counter() - started
                best, rows = None, []
                frame_count = engine.nsteps // engine.stride
                for j in range(1, cfg["sampling"]["candidates"]+1):
                    candidate_dir = candidate_attempt/f"candidate-{j:03d}"
                    candidate_dir.mkdir()
                    seed = seed_for(cfg, cycle, j)
                    selection.begin_candidate()
                    prefix = []
                    for frame, state in enumerate(engine.candidate(parent, seed, candidate_dir, cycle), 1):
                        state.validate(system.n)
                        if state.v is None:
                            raise ValueError("Candidate engine did not supply full velocities")
                        cv = float(selection.evaluate(state))
                        score = float(ranking(cv, cfg["selection"]["objective"],
                                              cfg["selection"].get("target"), cfg["selection"].get("period")))
                        rows.append((j, frame, seed, cv, score))
                        prefix.append((state.x[indices].astype(np.float32), state.box))
                        if best is None or score < best["score"]:
                            best = {"score": score, "row": rows[-1], "state": state, "path": prefix,
                                    "selection_state": selection.checkpoint()}
                    if len(prefix) != frame_count:
                        raise ValueError(f"Expected {frame_count} candidate frames, received {len(prefix)}")
                stage = candidate_attempt/"commit"
                stage.mkdir()
                j, frame, seed, cv, _ = best["row"]
                child = best["state"]
                selection.commit(best["selection_state"])
                metrics = {"selection": cv,
                           **{name: float(strategy.evaluate(child)) for name, strategy in observables.items()}}
                rec = {"cycle": cycle, "parent_cycle": cycle-1,
                       "parent_sha256": records[-1][1]["restart_sha256"] if records else meta["initial_sha256"],
                       "candidate": j, "frame": frame, "seed": seed,
                       "candidate_seeds": [seed_for(cfg, cycle, k) for k in range(1, cfg["sampling"]["candidates"]+1)],
                       "candidate_frames": frame_count,
                       "aggregate_md_ps": cycle*cfg["sampling"]["candidates"]*cfg["sampling"]["md_length_ps"],
                       "metrics": metrics, "selection_state": best["selection_state"],
                       "guidance_inference_count": int(cfg["selection"]["type"] == "fm"),
                       "guidance_and_parent_setup_seconds": guidance_seconds,
                       "scoring_and_md_wall_seconds": time.perf_counter() - started - guidance_seconds,
                       "all_projections_nonpositive": (max(row[3] for row in rows) <= 0
                                                         if cfg["selection"]["type"] == "fm" else None)}
                save_state(stage/"selected_restart.npz", child)
                restored = load_initial(stage/"selected_restart.npz").validate(system.n)
                if not all(np.array_equal(a, b) for a, b in ((child.x, restored.x), (child.v, restored.v),
                                                             (child.box, restored.box))):
                    raise RuntimeError("Selected state failed its checkpoint round trip")
                physical = best["path"][:frame]
                segment = {"positions_A": np.stack([x for x, _ in physical])}
                if child.box is not None:
                    segment["boxes_A"] = np.stack([box for _, box in physical])
                np.savez_compressed(stage/"selected_segment.npz", **segment)
                with (stage/"candidate_scores.csv").open("w", newline="") as stream:
                    writer = csv.writer(stream)
                    writer.writerow(("candidate", "frame", "seed", "cv", "ranking_key"))
                    writer.writerows(rows)
                for folder in sorted(candidate_attempt.glob("candidate-*")):
                    for name in ("engine.log", "energy.csv", "md.out", "md.in"):
                        if (folder/name).is_file():
                            logs = stage/"logs"/folder.name
                            logs.mkdir(parents=True, exist_ok=True)
                            shutil.copyfile(folder/name, logs/name)
                if cfg["selection"]["type"] == "fm":
                    np.save(stage/"atomic_velocity_A_per_flow.npy", selection.velocity)
                rec["restart_sha256"] = digest(stage/"selected_restart.npz")
                rec["segment_sha256"] = digest(stage/"selected_segment.npz")
                write_json(stage/"cycle.json", rec)
                for artifact in stage.rglob("*"):
                    if artifact.is_file():
                        with artifact.open("rb") as stream:
                            os.fsync(stream.fileno())
                for folder in (stage/"logs", stage):
                    if folder.is_dir():
                        sync_directory(folder)
                destination = root/"cycles"/f"{cycle:06d}"
                os.rename(stage, destination)
                sync_directory(destination.parent)
                records.append((destination, rec))
                parent = child
                write_json(candidate_attempt/"scratch_committed.json", {"cycle": cycle, "restart_sha256": rec["restart_sha256"]})
                progress(root, meta["initial_metrics"], records, meta["columns"])
                shutil.rmtree(candidate_attempt)
                print(f"Committed cycle {cycle}/{horizon}, {columns['selection']}={cv:.8g}", flush=True)
            except (Exception, KeyboardInterrupt) as error:
                write_json(candidate_attempt/"failure.json", {"cycle": cycle, "error": repr(error)})
                raise
    return root
