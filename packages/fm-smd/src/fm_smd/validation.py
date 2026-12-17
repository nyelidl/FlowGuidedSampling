"""Opt-in numerical check ported from the manuscript calibration."""
import numpy as np
from openmm import unit
from .bias import FORCE_GROUP, set_projection
from .system import snapshot

def _force_check(ctx,pos,lig,anchors,box):
    groups={FORCE_GROUP}
    ctx.setParameter('smd_center',.035)
    st=ctx.getState(energy=True,forces=True,groups=groups)
    original=st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    f=st.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer)
    def E(p):
        ctx.setPositions(p)
        return ctx.getState(energy=True,groups=groups).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    points=np.r_[lig[:4],[g[0] for g in anchors]]
    fd=np.empty((len(points),3))
    h=5e-4
    for i,atom in enumerate(points):
        for c in range(3):
            delta=np.zeros_like(pos);delta[atom,c]=h
            fd[i,c]=-(E(pos+delta)-E(pos-delta))/(2*h)
    err=np.max(np.abs(fd-f[points]))
    orbital=pos[anchors[0]].mean(axis=0)
    u=np.array([.7,.2,.4]);u/=np.linalg.norm(u)
    from scipy.spatial.transform import Rotation
    v=Rotation.from_rotvec(.35*u).as_matrix()
    rotated=pos.copy()
    all_rows=np.r_[np.concatenate(anchors),lig]
    rotated[all_rows]=(pos[all_rows]-orbital)@v+orbital+[.13,-.22,.09]
    # The force depends on these groups alone. Translate ligand by one PBC image.
    rotated[lig]+=box[0]
    invariance=abs(E(rotated)-original)
    ctx.setParameter('smd_center',0.)
    relative=err/max(np.max(np.abs(f[points])),1.)
    if relative>.025 or invariance>.015:
        raise RuntimeError(f'CUDA bias force or invariance validation failed: {err=} {relative=} {invariance=}')
    return dict(fd_max_error_kj_mol_nm=err,relative_error=relative,
                rigid_motion_and_PBC_energy_error_kj_mol=invariance,
                force_atoms=points.tolist(),displacement_nm=h)

def audit_context(force,ctx,pos,ligand,anchors,box,params,k):
    before=snapshot(ctx)
    checkpoint=ctx.createCheckpoint()
    results=_force_check(ctx,pos,ligand,anchors,box)
    ctx.loadCheckpoint(checkpoint)
    set_projection(force,ctx,params)
    after=snapshot(ctx)
    errors={key:float(np.max(np.abs(after[key]-value))) for key,value in before.items()}
    if max(errors.values())>1e-7:
        raise RuntimeError('Numerical audit changed the step-zero state')
    return dict(results,refresh_state_errors=errors)
