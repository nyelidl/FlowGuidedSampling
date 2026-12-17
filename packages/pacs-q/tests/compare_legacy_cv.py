"""Compare 1.2.6 Distance and RMSD on an identical three-frame fixture."""
import argparse
import importlib.util
from pathlib import Path
import tempfile

import MDAnalysis as mda
import numpy as np

from pacsq.config import configure
from pacsq.engines import load_initial
from pacsq.geometry import MolecularSystem, State
from pacsq.selection import MODULES


def main():
    call = argparse.ArgumentParser()
    call.add_argument("legacy_cv_file", type=Path)
    args = call.parse_args()
    spec = importlib.util.spec_from_file_location("legacy_cv", args.legacy_cv_file)
    original = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(original)
    demo = Path(__file__).resolve().parents[1]/"examples/demo_inputs"
    topology = demo/"system.prmtop"
    reference = demo/"ref.pdb"
    state = load_initial(demo/"init.npz")
    system = MolecularSystem(topology)
    selections = {
        "distance": {"type": "distance", "group1": "index 0", "group2": "index 3", "periodic": False},
        "rmsd": {"type": "rmsd", "group": "index 0 1 2", "reference": str(reference), "periodic": False},
    }
    upgrades = {}
    for name, sel in selections.items():
        cfg = configure({"system": {"topology": str(topology), "coordinates": str(demo/"init.npz")},
                         "selection": sel}, demo)
        upgrades[name] = MODULES[name].cls(system, cfg["selection"])

    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory)/"same.nc"
        u = mda.Universe(str(reference))
        u.dimensions = [30, 30, 30, 90, 90, 90]
        with mda.Writer(str(path), system.n, dt=.2) as writer:
            for movement, deformation in [(2, .4), (-1, .15), (0, .3)]:
                x = state.x.copy()
                x[3:] += movement
                x[1, 0] += deformation
                u.atoms.positions = x
                writer.write(u.atoms)
        legacy = {
            "distance": original.min_dis_single(str(topology), str(path), "index 0", "index 3"),
            "rmsd": original.min_rmsd_single(str(topology), str(path), str(reference), "index 0 1 2"),
        }
        data = mda.Universe(str(topology), str(path))
        for name, model in upgrades.items():
            values = [model.evaluate(State(ts.positions.astype(float), None, state.box)) for ts in data.trajectory]
            print(name, "legacy:", legacy[name], "upgrade:", (min(values), int(np.argmin(values))))
            assert np.argmin(values) == legacy[name][1]
            assert abs(min(values) - legacy[name][0]) < 2e-6


if __name__ == "__main__":
    main()
