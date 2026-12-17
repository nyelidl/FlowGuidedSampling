"""Validate a 5TI7 prediction and optionally both short sampling runs."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np


def check(path, sampling):
    with np.load(path / "results/prediction.npz", allow_pickle=False) as prediction:
        field = prediction["atomic_velocity"]
        if (field.shape != (25, 3) or not np.isfinite(field).all() or
                str(prediction["weights"]) != "ema" or float(prediction["flow_time"]) != 0.0
                or bool(prediction["near_zero"])):
            raise ValueError("Expected a finite, nonzero 25 × 3 EMA field at flow time zero.")
    print("5TI7          Verified 25 × 3 EMA field in results/prediction.npz")
    if not sampling:
        return
    cycle = path / "results_5ti7_smoke/cycles/000001"
    md = json.loads((cycle / "cycle.json").read_text())
    if (md["cycle"] != 1 or md["aggregate_md_ps"] != 0.2 or
            not np.isfinite(md["metrics"]["selection"])):
        raise ValueError("Incomplete or non-finite FM-PaCS-MD cycle.")
    smd = path / "results/smoke"
    status = json.loads((smd / "status.json").read_text())
    if status["state"] != "complete" or status["step"] != 500 or status["physical_ps"] != 1.0:
        raise ValueError("Expected a completed 1 ps FM-SMD test.")
    chunk = smd / "chunk_00000500"
    for folder, file in [(cycle, "selected_restart.npz"), (chunk, "restart.npz")]:
        with np.load(folder / file, allow_pickle=False) as data:
            for key in data.files:
                if data[key].dtype.kind == "f" and not np.isfinite(data[key]).all():
                    raise ValueError(f"Non-finite {file} values in {key}")
    with (chunk / "bias.csv").open() as f:
        rows = list(csv.DictReader(f))
        if not rows or not all(np.isfinite(float(r["bias_kcal_mol"])) for r in rows):
            raise ValueError("Missing or non-finite bias records.")
    steering = json.loads((chunk / "updates.json").read_text())[0]
    for other in (np.load(cycle / "atomic_velocity_A_per_flow.npy"),
                  steering["atomic_velocity_A_per_flow"]):
        np.testing.assert_allclose(other, field, atol=1e-4, rtol=1e-5)
    print("5TI7          Both restarts are finite and the three initial fields agree.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path, nargs="?", default=Path(__file__).resolve().parents[1] / "runs/5ti7")
    parser.add_argument("--sampling", action="store_true", help="Also check PaCS-Q and FM-SMD results")
    args = parser.parse_args()
    try:
        check(args.case, args.sampling)
    except (OSError, KeyError, ValueError, IndexError) as exc:
        parser.error(str(exc))
