"""Replay 100 fixed-field steps twice after the 20 ps 5TI7 example.

From the repository root after running packages/fm-smd/examples/5ti7:
python packages/fm-smd/tests/check_checkpoint_replay.py runs/5ti7-steering/short.yaml
"""
import argparse
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from openmm import app, unit

from fm_smd.bias import moving_langevin,projection_force
from fm_smd.config import load_config, time_grid
from fm_smd.simulation import refresh
from fm_smd.system import platform_for,read_state,snapshot


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('config',type=Path,help='YAML file used to run the 20 ps example')
    config=parser.parse_args().config.resolve()
    if config.is_dir():
        config=config/'smoke.yaml'
    cfg=load_config(config)
    dt,total,interval,_,chunk=time_grid(cfg)
    if total < 2*chunk or interval < 100 or not cfg['output'].get('export_atomic_field'):
        parser.error('Use the 20 ps example with two checkpoint segments and exported fields.')
    output=Path(cfg['output']['directory'])
    manifest=json.loads((output/'resolved_config.json').read_text())
    anchors=np.asarray(manifest['anchor_indices'])
    ligand=np.asarray(manifest['ligand_indices'])
    topology=app.AmberPrmtopFile(cfg['system']['topology'])
    prior=output/f'chunk_{chunk:08d}'
    phase=read_state(prior/'restart.npz')
    box=phase['box_nm']
    xyz=phase['positions_nm'].copy()
    with np.load(prior/'restart.npz') as z:
        xyz[manifest['solute_indices']]=z['last_whole_solute_nm']
    next_field=json.loads((output/f'chunk_{2*chunk:08d}'/'updates.json').read_text())[0]
    assert next_field['start_step']==chunk
    field=SimpleNamespace(atomic_velocity=np.asarray(next_field['atomic_velocity_A_per_flow'],np.float32),
                          near_zero=next_field['near_zero'])
    platform,props=platform_for(cfg['simulation'])
    def once():
        s=topology.createSystem(nonbondedMethod=app.PME,nonbondedCutoff=1*unit.nanometer,
                                  constraints=app.HBonds,rigidWater=True)
        f=projection_force(anchors,ligand,box,cfg['bias']['spring_constant_kcal_mol_A2'])
        s.addForce(f)
        it=moving_langevin(dt,cfg['simulation']['temperature_K'],cfg['simulation']['friction_ps_inverse'],
                           cfg['bias']['pulling_speed_A_ps'],manifest['seed'])
        sim=app.Simulation(topology.topology,s,it,platform,props)
        sim.loadCheckpoint(str(prior/'checkpoint.chk'))
        refresh(f,sim.context,it,xyz,ligand,anchors,field,cfg['bias'],dt)
        sim.step(100)
        state=snapshot(sim.context)
        state['center_nm']=sim.context.getParameter('smd_center')
        state['pull_work_kj_mol']=it.getGlobalVariableByName('pull_work')
        return state
    a,b=once(),once()
    diff={k:float(np.max(abs(a[k]-b[k]))) for k in a}
    assert diff['positions_nm']<1e-5 and diff['velocities_nm_ps']<1e-3 and diff['box_nm']==0
    assert diff['center_nm']<1e-12 and diff['pull_work_kj_mol']<1e-4
    (config.parent/'checkpoint_replay.json').write_text(json.dumps(diff,indent=2)+'\n')
    print(diff)


if __name__=='__main__':
    main()
