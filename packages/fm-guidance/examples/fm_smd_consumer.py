"""Mock SMD caller refreshing vectors on externally provided configurations."""
import argparse
import numpy as np
from fm_guidance import GuidanceModel


def refresh_fields(model,system,coordinate_stream):
    for protein_positions,ligand_positions in coordinate_stream:
        # The external program owns physical time, coordinate imaging and force evaluation.
        yield model.predict(system,protein_positions,ligand_positions,flow_time=0.)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ('checkpoint','graph','graph_ligand','coordinates'):
        parser.add_argument(arg)
    opts=parser.parse_args()
    model=GuidanceModel.from_checkpoint(opts.checkpoint)
    system=model.prepare_system(graph=opts.graph,graph_ligand=opts.graph_ligand)
    with np.load(opts.coordinates) as frame:
        p,q=frame['protein_positions'],frame['ligand_positions']
    # These are mock incoming coordinates, not a molecular trajectory.
    for result in refresh_fields(model,system,[(p,q),(p,q+.05)]):
        print(result.atomic_velocity.shape, result.atomic_rms_speed, result.near_zero)


if __name__=='__main__':
    main()
