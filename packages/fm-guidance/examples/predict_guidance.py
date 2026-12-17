"""Predict manifold velocities and their Cartesian atomic conversion."""
import argparse
from dataclasses import asdict
from pathlib import Path

import numpy as np

from fm_guidance import GuidanceModel


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('checkpoint', 'graph', 'graph_ligand', 'coordinates'):
        parser.add_argument(name, type=Path)
    parser.add_argument('--weights', choices=('raw', 'ema'), default='ema')
    parser.add_argument('--device', default='cpu')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    model = GuidanceModel.from_checkpoint(args.checkpoint, args.device, args.weights)
    system = model.prepare_system(graph=args.graph, graph_ligand=args.graph_ligand)
    with np.load(args.coordinates) as frame:
        field = model.predict(system, frame['protein_positions'], frame['ligand_positions'])
    args.output.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.output, **asdict(field))


if __name__ == '__main__':
    main()
