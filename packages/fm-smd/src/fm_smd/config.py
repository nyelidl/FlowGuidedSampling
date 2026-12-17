"""Load fully specified FM-SMD settings and validate the time grid."""
from pathlib import Path
import copy
import math

import yaml

REQUIRED={
    'system':{'topology','coordinates','atom_map','ligand_structure'},
    'guidance':{'checkpoint','graph','graph_ligand','device','flow_time','update_interval_ps'},
    'bias':{'spring_constant_kcal_mol_A2','pulling_speed_A_ps'},
    'simulation':{'timestep_fs','temperature_K','friction_ps_inverse','duration_ns','seed','platform'},
    'output':{'directory','trajectory_interval_ps','checkpoint_interval_ps'},
}
OPTIONAL={'system':set(),'guidance':{'weights'},'bias':set(),
          'simulation':{'plugin_directory','device_index','threads'},
          'output':{'export_atomic_field','force_audit'}}
FILE_KEYS={'topology','coordinates','atom_map','ligand_structure','checkpoint','graph',
           'graph_ligand','directory','plugin_directory'}


def load_config(value):
    if isinstance(value,dict):
        conf=copy.deepcopy(value)
        base=Path.cwd()
    else:
        path=Path(value).resolve()
        conf=yaml.safe_load(path.read_text())
        base=path.parent
    if not isinstance(conf,dict) or set(conf)!=set(REQUIRED):
        raise ValueError('Configuration requires system, guidance, bias, simulation and output sections')
    for section,fields in REQUIRED.items():
        values=conf[section]
        if not isinstance(values,dict) or not fields<=values.keys() or values.keys()-fields-OPTIONAL[section]:
            raise ValueError(f'Invalid or missing configuration keys in {section}')
        for key in FILE_KEYS & values.keys():
            values[key]=str((base/values[key]).resolve())
            if key!='directory' and not Path(values[key]).exists():
                raise FileNotFoundError(values[key])
    if number(conf['guidance']['flow_time'],'flow_time',allow_zero=True)!=0:
        raise ValueError('The validated FM-SMD protocol refreshes at flow_time 0')
    if conf['guidance'].get('weights') not in (None,'ema','raw'):
        raise ValueError('weights must be ema or raw')
    if conf['simulation']['platform'] not in ('CUDA','OpenCL','CPU','Reference'):
        raise ValueError('Unknown or unsupported OpenMM platform')
    seed=conf['simulation']['seed']
    if type(seed) is not int or not 1<=seed<2**31:
        raise ValueError('Use a positive integer seed below 2^31')
    for key in ('temperature_K','friction_ps_inverse'):
        number(conf['simulation'][key],key)
    for key,val in conf['bias'].items():
        number(val,key,allow_zero=True)
    for key in ('export_atomic_field','force_audit'):
        if key in conf['output'] and type(conf['output'][key]) is not bool:
            raise ValueError(f'{key} must be a YAML boolean')
    time_grid(conf)
    return conf


def number(value,name,allow_zero=False):
    if isinstance(value,bool) or not isinstance(value,(int,float)) or not math.isfinite(value):
        raise ValueError(f'{name} must be a finite number')
    if value<0 or (not allow_zero and value==0):
        raise ValueError(f'{name} must be {"nonnegative" if allow_zero else "positive"}')
    return float(value)


def exact_steps(ps,dt):
    n=round(ps/dt)
    if n<1 or not math.isclose(ps,n*dt,rel_tol=0,abs_tol=1e-9):
        raise ValueError(f'{ps:g} ps must be a positive multiple of the timestep ({dt:g} ps)')
    return n


def time_grid(c):
    sim=c['simulation']
    dt=number(sim['timestep_fs'],'timestep_fs')*.001
    total=exact_steps(number(sim['duration_ns'],'duration_ns')*1000,dt)
    interval=exact_steps(number(c['guidance']['update_interval_ps'],'update_interval_ps'),dt)
    stride=exact_steps(number(c['output']['trajectory_interval_ps'],'trajectory_interval_ps'),dt)
    chunk=exact_steps(number(c['output']['checkpoint_interval_ps'],'checkpoint_interval_ps'),dt)
    if total%interval or chunk%interval or interval%stride:
        raise ValueError('Duration and checkpoint interval must divide into guidance intervals, and guidance must divide into saved-frame steps')
    return dt,total,interval,stride,chunk
