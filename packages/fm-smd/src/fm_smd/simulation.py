"""Continuous FM-SMD, with durable checkpoints at guidance boundaries."""
import csv
import fcntl
from importlib.metadata import version
import json
from pathlib import Path
import shutil
import time

import numpy as np
import openmm
from openmm import app, unit, Vec3

from fm_guidance import GuidanceModel
from .bias import (FORCE_GROUP,KCAL_A2_TO_KJ_NM2,anchor_groups,evaluate,guide_parameters,
                   moving_langevin,orthorhombic,projection_force,set_projection)
from .config import load_config,time_grid,exact_steps
from .system import AtomMap,digest,platform_for,positions,read_state,restore,snapshot


def json_file(path, record):
    tmp=path.with_name('.'+path.name+'.tmp')
    tmp.write_text(json.dumps(record,indent=2,allow_nan=False,
                              default=lambda x:x.item() if isinstance(x,np.generic) else x.tolist())+'\n')
    tmp.replace(path)


def look(path):
    return json.loads(path.read_text())


def refresh(force,ctx,integrator,parent,ligand,anchors,prediction,bias,dt):
    raw=np.asarray(prediction.atomic_velocity)
    if raw.shape!=(len(ligand),3) or not np.isfinite(raw).all():
        raise ValueError('FM-Guidance returned an invalid mapped Cartesian field')
    zero=bool(prediction.near_zero)
    field=np.zeros_like(raw) if zero else raw
    params=guide_parameters(parent,ligand,anchors,field)
    k=0. if zero else bias['spring_constant_kcal_mol_A2']
    speed=0. if zero else bias['pulling_speed_A_ps']
    set_projection(force,ctx,params)
    ctx.setParameter('smd_center',0.)
    ctx.setParameter('smd_k',k*KCAL_A2_TO_KJ_NM2)
    integrator.setGlobalVariableByName('smd_delta',speed*.1*dt)
    s0=force.getCollectiveVariableValues(ctx)[0]
    if abs(s0)>2e-4:
        raise RuntimeError(f'Refreshed CV differs from zero: {s0:g} nm')
    return params,k,s0


def observe(ctx,it,params,x,atom_map,anchors,box,update_work,k):
    state=ctx.getState(energy=True,forces=True,parameterDerivatives=True,groups={FORCE_GROUP})
    energy=state.getPotentialEnergy().value_in_unit(unit.kilocalorie_per_mole)
    forces=np.asarray(state.getForces(asNumpy=True).value_in_unit(unit.kilocalorie_per_mole/unit.angstrom))
    s=evaluate(x,atom_map.ligand,anchors,params,box)*10
    center=ctx.getParameter('smd_center')*10
    difference=abs(.5*k*(s-center)**2-energy)
    if difference>.005:
        raise RuntimeError(f'Physical CV energy disagrees with numerical reference by {difference:g} kcal/mol')
    pulling=it.getGlobalVariableByName('pull_work')/4.184
    magnitudes=np.linalg.norm(forces,axis=1)
    return dict(projection_A=s,target_A=center,bias_kcal_mol=energy,pull_work_kcal_mol=pulling,
                update_work_kcal_mol=update_work,total_work_kcal_mol=pulling+update_work,
                energy_consistency_error_kcal_mol=difference,
                max_ligand_bias_force_kcal_mol_A=magnitudes[atom_map.ligand].max(),
                max_protein_bias_force_kcal_mol_A=magnitudes[atom_map.protein].max(),
                net_bias_force_kcal_mol_A=np.linalg.norm(forces.sum(axis=0)))


def write_pdb(path,amap,coords):
    tmp=path.with_suffix('.pdb.tmp')
    with tmp.open('w') as f:
        app.PDBFile.writeFile(amap.solute_topology,coords[amap.keep]*unit.nanometer,f,keepIds=True)
    tmp.replace(path)


def arm_guidance(c,amap):
    g=c['guidance']
    model=GuidanceModel.from_checkpoint(g['checkpoint'],device=g['device'],weights=g.get('weights'))
    prepared=model.prepare_system(graph=g['graph'],graph_ligand=g['graph_ligand'],
        ligand=c['system']['ligand_structure'],protein_indices=amap.receptor,ligand_indices=amap.ligand)
    if not (np.array_equal(prepared.protein_indices,amap.receptor) and np.array_equal(prepared.ligand_indices,amap.ligand)):
        raise ValueError('FM-Guidance input maps differ from the topology mapping')
    return model,prepared


def verify_checkpoint(sim,directory,interval,amap):
    marker=look(directory/'commit.json')
    for name,sha in marker['sha256'].items():
        if digest(directory/name)!=sha:
            raise ValueError(f'Committed restart checksum failed for {name}')
    sim.loadCheckpoint(str(directory/'checkpoint.chk'))
    if sim.currentStep!=marker['step'] or sim.currentStep%interval:
        raise ValueError('Checkpoint must match its committed step and guidance boundary')
    keep=snapshot(sim.context)
    with np.load(directory/'restart.npz',allow_pickle=False) as saved:
        errors={k:float(np.max(abs(saved[k]-val))) for k,val in keep.items()}
        parent=keep['positions_nm'].copy()
        parent[amap.keep]=saved['last_whole_solute_nm']
    if max(errors.values())>1e-10:
        raise RuntimeError(f'Checkpoint state failed round-trip validation: {errors}')
    return marker,parent,errors


def run(config, *, checkpoint=None, stop_after_ps=None):
    """Run or restart FM-SMD from a YAML path or settings dict.

    A restart uses a committed checkpoint and its sibling metadata. For unattended
    scheduling, stop_after_ps can request a clean stop at a checkpoint boundary.
    """
    c=load_config(config)
    out=Path(c['output']['directory'])
    out.mkdir(parents=True,exist_ok=True)
    with (out/'run.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        return _run(c,out,checkpoint,stop_after_ps)


def _run(c,out,checkpoint,stop_after_ps):
    begin=time.perf_counter()
    dt,total,interval,stride,chunk=time_grid(c)
    sim_cfg,inputs,guide_cfg,output=(c[k] for k in ('simulation','system','guidance','output'))
    limit=total if stop_after_ps is None else exact_steps(stop_after_ps,dt)
    if (limit%chunk and limit!=total) or limit>total:
        raise ValueError('Requested partial stop must be an in-budget checkpoint boundary')
    topology=app.AmberPrmtopFile(inputs['topology'])
    start=read_state(inputs['coordinates'])
    box=start['box_nm']
    if not np.isfinite(box).all() or min(orthorhombic(box))<=2.:
        raise ValueError('PME with a 1 nm cutoff needs a finite orthorhombic box over 2 nm per axis')
    n=topology.topology.getNumAtoms()
    if any(start[k].shape!=(n,3) or not np.isfinite(start[k]).all() for k in ('positions_nm','velocities_nm_ps')):
        raise ValueError('Restart coordinates and velocities must be finite and match the topology')
    amap=AtomMap(topology.topology,look(Path(inputs['atom_map'])),inputs['ligand_structure'],digest(inputs['topology']))
    amap.solute_topology.setPeriodicBoxVectors(tuple(Vec3(*v) for v in box)*unit.nanometer)
    parent=amap.reconstruct(start['positions_nm'],box)
    anchors=anchor_groups(amap.backbone,parent)
    if any(len(a)!=8 for a in anchors) or not any(set(np.concatenate(anchors)).issubset(chain) for chain in amap.chains):
        raise ValueError('All three eight-atom frame groups must be on one whole protein molecule')
    anchor_ids=np.concatenate(anchors)
    image_change=parent[anchor_ids]-start['positions_nm'][anchor_ids]
    if np.max(np.abs(image_change-image_change[0]))>1e-6:
        raise ValueError('Prepare a whole protein image in the initial physical restart')
    system=topology.createSystem(nonbondedMethod=app.PME,nonbondedCutoff=1*unit.nanometer,
                                 constraints=app.HBonds,rigidWater=True)
    if any(f.getForceGroup()==FORCE_GROUP for f in system.getForces()):
        raise ValueError('Bias force group is already used by the physical system')
    platform,properties=platform_for(sim_cfg)
    bias=c['bias']
    force=projection_force(anchors,amap.ligand,box,bias['spring_constant_kcal_mol_A2'])
    system.addForce(force)
    integrator=moving_langevin(dt,sim_cfg['temperature_K'],sim_cfg['friction_ps_inverse'],
                               bias['pulling_speed_A_ps'],sim_cfg['seed'])
    model,prepared=arm_guidance(c,amap)
    manifest=dict(configuration=c,openmm_version=openmm.__version__,fm_guidance_version=version('FM-Guidance'),
        fm_smd_version=version('FM-SMD'),actual_model_weights=model.weights,platform_properties=properties,
        topology_sha256=digest(inputs['topology']),starting_state_sha256=digest(inputs['coordinates']),
        mapping_sha256=digest(inputs['atom_map']),ligand_sdf_sha256=digest(inputs['ligand_structure']),
        fm_checkpoint_sha256=digest(guide_cfg['checkpoint']),graph_sha256=digest(guide_cfg['graph']),
        graph_ligand_sha256=digest(guide_cfg['graph_ligand']),seed=sim_cfg['seed'],anchor_indices=anchors,
        ligand_indices=amap.ligand,ligand_openmm_atom_names=amap.order_names,
        protein_N_CA_C_indices=amap.receptor,solute_indices=amap.keep,
        ensemble='NVT',constraints='HBonds',nonbonded='PME',cutoff_nm=1.)
    normalized=json.loads(json.dumps(manifest,default=lambda x:x.tolist()))
    mp=out/'resolved_config.json'
    existing=sorted(out.glob('chunk_*'))
    update_work=old_bias=elapsed_before=0.
    sim=app.Simulation(topology.topology,system,integrator,platform,properties)
    ctx=sim.context
    restore(ctx,start)
    if checkpoint is None:
        if mp.exists() or existing:
            raise FileExistsError('Existing run detected. Use explicit resume or a new output directory.')
        json_file(mp,normalized)
        write_pdb(out/'initial.pdb',amap,parent)
    else:
        path=Path(checkpoint).resolve()
        if not existing or path!=existing[-1]/'checkpoint.chk':
            raise ValueError('Resume requires the most recent committed checkpoint in the configured output directory')
        if not mp.is_file() or look(mp)!=normalized:
            raise ValueError('Restart configuration or immutable input digests differ')
        marker,parent,errors=verify_checkpoint(sim,path.parent,interval,amap)
        if not np.array_equal(snapshot(ctx)['box_nm'],box):
            raise ValueError('Fixed NVT box changed in checkpoint')
        update_work=marker['update_work_kcal_mol']
        old_bias=marker['last_bias_kcal_mol']
        elapsed_before=marker['elapsed_seconds']
        json_file(out/'resume_validation.json',dict(resumed_step=sim.currentStep,
                  state_max_absolute_errors=errors,time_ps=ctx.getTime().value_in_unit(unit.picosecond)))
    if sim.currentStep>=limit:
        raise ValueError('Requested stop is at or before the resumed step')
    rows,updates,coords=[],[],[]
    while sim.currentStep<limit:
        step=sim.currentStep
        raw=positions(ctx)
        parent=amap.reconstruct(raw,box,parent)
        start_clock=time.perf_counter()
        xyz_A=parent*10.
        field=model.predict(prepared,xyz_A,xyz_A,flow_time=0.)
        inference=time.perf_counter()-start_clock
        params,k,s0=refresh(force,ctx,integrator,parent,amap.ligand,anchors,field,bias,dt)
        new_bias=.5*k*(s0*10)**2
        if step==0 and output.get('force_audit',False) and k>0:
            from .validation import audit_context
            json_file(out/'force_validation.json',audit_context(force,ctx,raw,amap.ligand,anchors,box,params,k))
        increment=new_bias-old_bias
        update_work+=increment
        diagnostics=dict(start_step=step,physical_ps=step*dt,flow_time=0.,inference_s=inference,
                 near_zero=field.near_zero,atomic_rms_A_per_flow=field.atomic_rms_speed,
                 projection_after_reset_A=s0*10,work_at_update_kcal_mol=increment,
                 old_bias_kcal_mol=old_bias,new_bias_kcal_mol=new_bias)
        if output.get('export_atomic_field',False):
            diagnostics.update(atomic_velocity_A_per_flow=field.atomic_velocity,
                 projection_parameters_nm=params,translation_A_per_flow=field.translation,
                 rotation_rad_per_flow=field.rotation,torsion_rad_per_flow=field.torsion)
        updates.append(diagnostics)
        for j in range(interval//stride):
            tic=time.perf_counter()
            sim.step(stride)
            elapsed=time.perf_counter()-tic
            raw=positions(ctx)
            whole=amap.reconstruct(raw,box,parent)
            observed=observe(ctx,integrator,params,raw,amap,anchors,box,update_work,k)
            rows.append(dict(step=sim.currentStep,physical_ps=sim.currentStep*dt,
                 guide_start_step=step,interval_end=j+1==interval//stride,integration_s=elapsed,**observed))
            coords.append(whole[amap.keep])
        parent=whole
        old_bias=rows[-1]['bias_kcal_mol']
        if sim.currentStep%chunk==0 or sim.currentStep==limit:
            elapsed=elapsed_before+time.perf_counter()-begin
            folder=out/f'chunk_{sim.currentStep:08d}'
            commit(folder,sim,amap,parent,box,dt,stride,rows,updates,coords,update_work,elapsed)
            state='complete' if sim.currentStep==total else ('paused' if sim.currentStep==limit else 'running')
            json_file(out/'status.json',dict(state=state,step=sim.currentStep,physical_ps=sim.currentStep*dt,
                      elapsed_seconds=elapsed,checkpoint=str(folder/'checkpoint.chk')))
            write_pdb(out/'final.pdb',amap,parent)
            rows.clear();updates.clear();coords.clear()
    return look(out/'status.json')


def commit(folder,sim,amap,parent,box,dt,stride,rows,updates,coords,update_work,elapsed):
    tmp=folder.with_name('.'+folder.name+'.tmp')
    if tmp.exists():
        shutil.rmtree(tmp)
    tmp.mkdir()
    sim.saveCheckpoint(str(tmp/'checkpoint.chk'))
    np.savez_compressed(tmp/'restart.npz',**snapshot(sim.context),last_whole_solute_nm=parent[amap.keep])
    with (tmp/'bias.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader();writer.writerows(rows)
    json_file(tmp/'updates.json',updates)
    with (tmp/'trajectory.dcd').open('wb') as f:
        dcd=app.DCDFile(f,amap.solute_topology,dt*unit.picosecond,firstStep=rows[0]['step'],interval=stride)
        for p in coords:
            dcd.writeModel(p*unit.nanometer,periodicBoxVectors=box*unit.nanometer)
    hashes={p.name:digest(p) for p in tmp.iterdir()}
    json_file(tmp/'commit.json',dict(step=sim.currentStep,frames=len(rows),updates=len(updates),
              update_work_kcal_mol=update_work,last_bias_kcal_mol=rows[-1]['bias_kcal_mol'],
              elapsed_seconds=elapsed,sha256=hashes))
    tmp.rename(folder)
