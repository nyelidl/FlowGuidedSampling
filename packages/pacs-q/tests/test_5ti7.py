"""Check FM-PaCS-MD scoring on the 5TI7 example without running MD."""
import os
from pathlib import Path

import numpy as np
import pytest

from pacsq.config import load
from pacsq.engines import load_initial
from pacsq.geometry import MolecularSystem, State
from pacsq.selection import FMProjection, ranking


def test_5ti7_ranking():
    directory = os.environ.get("FGS_5TI7")
    if not directory:
        pytest.skip("Set FGS_5TI7 to the prepared 5TI7 example directory")
    case = Path(directory)
    cfg = load(case / "pacsq-smoke.yaml")
    system = MolecularSystem(cfg["system"]["topology"])
    parent = load_initial(cfg["system"]["coordinates"]).validate(system.n)
    selection = FMProjection(system, cfg["selection"])
    selection.begin_cycle(parent)
    with np.load(case / "results/prediction.npz", allow_pickle=False) as field:
        expected = field["atomic_velocity"].astype(float)
    assert expected.shape == (25, 3) and np.isfinite(expected).all()
    np.testing.assert_allclose(selection.velocity, expected, atol=1e-4, rtol=1e-5)

    # A displacement parallel to the field projects to its signed RMS length in Å.
    direction = expected / np.sqrt(np.mean(np.sum(expected**2, axis=1)))
    distances = [0.0, 0.01, -0.01]
    scores = []
    for distance in distances:
        xyz = parent.x.copy()
        xyz[selection.heavy] += distance * direction
        scores.append(selection.evaluate(State(xyz, parent.v, parent.box)))
    np.testing.assert_allclose(scores, distances, atol=1e-7)
    np.testing.assert_array_equal(np.argsort(ranking(scores, cfg["selection"]["objective"])), [1, 0, 2])
