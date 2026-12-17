"""Mock PaCS-Q consumer over supplied arrays. This example contains no simulation."""
import argparse
import numpy as np
from fm_guidance import GuidanceModel


def projection_scores(prediction, parent, candidates, *, min_rms_speed=1e-6):
    """Candidate displacements must use the same protein-aligned, whole coordinates."""
    field=prediction.atomic_velocity
    parent=np.asarray(parent)[prediction.ligand_indices]
    candidates=np.asarray(candidates)[:,prediction.ligand_indices]
    if candidates.ndim!=3 or candidates.shape[1:]!=parent.shape or not np.isfinite(candidates).all():
        raise ValueError('Expected finite (candidates, atoms, 3) coordinates')
    if prediction.atomic_rms_speed<=min_rms_speed:
        raise ValueError('Cannot normalize a near-zero field')
    return -np.einsum('ni,cni->c',field,candidates-parent)/(np.sqrt(len(field))*np.linalg.norm(field))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ('checkpoint','graph','graph_ligand','coordinates'):
        parser.add_argument(arg)
    opts=parser.parse_args()
    model=GuidanceModel.from_checkpoint(opts.checkpoint)
    system=model.prepare_system(graph=opts.graph,graph_ligand=opts.graph_ligand)
    with np.load(opts.coordinates) as frame:
        p,q=frame['protein_positions'],frame['ligand_positions']
    prediction=model.predict(system,p,q)
    # Illustrative displacements only. Replace these with externally aligned candidate arrays.
    candidates=np.stack([q,q+.1,q-.1])
    print(projection_scores(prediction,q,candidates))


if __name__=='__main__':
    main()
