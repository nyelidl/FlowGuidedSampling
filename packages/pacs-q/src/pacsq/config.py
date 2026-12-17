"""Configuration resolution and registry-backed templates."""
import importlib.util
from pathlib import Path

import yaml

from . import __version__

from .engines import ENGINES
from .schema import Field, NUMBER, REQUIRED, read_yaml, resolve
from .selection import MODULES, OBJECTIVES

SYSTEM = {
    "topology": Field(str, "Full-system AMBER topology", path=True),
    "coordinates": Field(str, "AMBER restart or full-state NPZ", path=True)
}
SAMPLING = {
    "cycles": Field(int, "Number of committed selection cycles", 100, lower=1),
    "candidates": Field(int, "Independent trajectories per cycle", 5, lower=1),
    "md_length_ps": Field(NUMBER, "Integration duration of each candidate", 100., "ps", lower=.00001),
    "seed_protocol": Field(str, "Candidate seed formula", "pacsq_v2", choices=("pacsq_v2", "manuscript")),
    "system_id": Field(str, "Exact benchmark system key for manuscript seed formula", None),
    "replica": Field(int, "Replica index for manuscript seed formula", None, lower=1)
}
OUTPUT = {
    "directory": Field(str, "Run directory relative to the YAML file", "results"),
    "trajectory_interval_ps": Field(NUMBER, "Candidate scoring and trajectory interval", 2., "ps", lower=.00001),
    "energy_interval_ps": Field(NUMBER, "Optional OpenMM energy logging interval", None, "ps", lower=.00001),
    "checkpoint_interval_ps": Field(NUMBER, "Optional OpenMM transient scratch checkpoint interval", None, "ps", lower=.00001),
    "strip_water": Field(bool, "Remove recognized water residues from trajectories only", False),
    "strip_ions": Field(bool, "Remove residues in removable_ions from trajectories only", False),
    "removable_ions": Field(list, "Explicit removable monatomic ion residue names", [])
}


def check_dependencies(dependencies):
    for name in dependencies:
        if importlib.util.find_spec(name) is None:
            raise ValueError(f"Required optional dependency not installed: {name}")


def resolve_selection(given, base, engine_name):
    if not isinstance(given, dict):
        raise ValueError("Selection must be a mapping")
    key = given.get("type")
    if key not in MODULES:
        raise ValueError(f"Unknown selection {key}; choose from {', '.join(MODULES)}")
    module = MODULES[key]
    if engine_name not in module.engines:
        raise ValueError(f"{key} does not support engine {engine_name}")
    choice = given.get("objective", module.objectives[0])
    if choice not in module.objectives:
        raise ValueError(f"Unsupported objective {choice} for {key}")
    schema = module.fields.copy()
    if choice == "target":
        schema["target"] = Field(NUMBER, "Target CV value", unit=module.units)
        schema["period"] = Field(NUMBER, "Optional period of a circular CV", None, module.units, lower=1e-8)
    resolved = resolve(schema, {k: v for k, v in given.items() if k not in ("type", "objective")},
                       "selection", base)
    check_dependencies(module.dependencies)
    if key == "fm":
        if bool(resolved["graph"]) != bool(resolved["graph_ligand"]):
            raise ValueError("Provide both graph and graph_ligand")
        if (resolved["graph"] or resolved["protein"]) and not resolved["mapping"]:
            raise ValueError("An explicit FM graph or receptor PDB requires its corresponding atom mapping")
        if resolved["esm_cache"] is not None:
            path = (base / resolved["esm_cache"]).resolve()
            if path.exists() and not path.is_dir():
                raise ValueError("ESM cache path is not a directory")
            resolved["esm_cache"] = str(path)
    return {"type": key, "objective": choice, **resolved}


def configure(raw, base):
    if not isinstance(raw, dict):
        raise ValueError("Expected root YAML mapping")
    if extra := raw.keys() - {"system", "sampling", "engine", "selection", "output", "observables"}:
        raise ValueError(f"Unknown YAML sections: {sorted(extra)}")
    given = raw.get("engine", {})
    if not isinstance(given, dict):
        raise ValueError("Engine must be a mapping")
    e = given.get("type", "openmm")
    if e not in ENGINES:
        raise ValueError(f"Unknown engine {e}; choose from {', '.join(ENGINES)}")
    adapter = ENGINES[e]
    check_dependencies(adapter.dependencies)
    values = resolve(adapter.fields, {k: v for k, v in given.items() if k not in {"type", *adapter.sections}},
                     "engine", base)
    values.update({key: resolve(fields, given.get(key, {}), f"engine.{key}", base)
                   for key, fields in adapter.sections.items()})
    if e == "openmm":
        s = values["simulation"]
        for key, default in (("pressure_bar", 1.0), ("barostat_interval_steps", 25)):
            if s["ensemble"] == "NPT":
                if s[key] is None:
                    s[key] = default
            elif s[key] is not None:
                raise ValueError(f"{key} applies only to NPT")
        if (s["ensemble"] == "NVE") != (s["integrator"] == "verlet"):
            raise ValueError("NVE requires Verlet; NVT and NPT require a Langevin integrator")
    cfg = {key: resolve(spec, raw.get(key, {}), key, base)
           for key, spec in (("system", SYSTEM), ("sampling", SAMPLING), ("output", OUTPUT))}
    if cfg["sampling"]["seed_protocol"] == "manuscript" and (not cfg["sampling"]["system_id"] or
                                                            cfg["sampling"]["replica"] is None):
        raise ValueError("Manuscript seed protocol requires system_id and replica")
    if e in ("amber", "qmmm"):
        sources = values["auxiliary_inputs"]
        if not all(isinstance(name, str) and name for name in sources):
            raise ValueError("Native auxiliary_inputs must be a list of file paths")
        sources = [(base / name).resolve() for name in sources]
        reserved = {"md.in", "md.out", "engine.log", "candidate.nc", "parent.rst7", "final.rst7"}
        names = {file.name for file in sources}
        if names & reserved or len(names) != len(sources) or not all(file.is_file() for file in sources):
            raise ValueError("Missing, duplicate or conflicting native auxiliary input")
        values["auxiliary_inputs"] = [str(file) for file in sources]
    cfg["engine"] = {"type": e, **values}
    cfg["selection"] = resolve_selection(raw.get("selection"), base, e)
    observables = raw.get("observables", {})
    if not isinstance(observables, dict):
        raise ValueError("observables must be a mapping of name to global CV")
    cfg["observables"] = {}
    for name, spec in observables.items():
        if not isinstance(name, str) or not name.isidentifier() or name in {"cycle", "aggregate_md_ps", "selection"}:
            raise ValueError(f"Invalid observable name: {name}")
        resolved = resolve_selection(spec, base, e)
        if resolved["type"] in ("fm", "signed_distance"):
            raise ValueError("Only global CVs can be recorded as observables")
        cfg["observables"][name] = resolved
    cfg["output"]["directory"] = str((base / cfg["output"]["directory"]).resolve())
    return cfg


def template(module_name, engine_name):
    module = MODULES[module_name]
    engine = ENGINES[engine_name]
    if engine_name not in module.engines:
        raise ValueError(f"{module_name} incompatible with {engine_name}")

    def emit(fields, indent):
        for name, field in fields.items():
            if field.advanced:
                continue
            default = field.default if field.default is not REQUIRED else (
                "REQUIRED" if field.kind in (str, (str, list)) else None)
            unit = f" [{field.unit}]" if field.unit else ""
            required = " (required)" if field.default is REQUIRED else ""
            yield " "*indent + f"# {field.description}{unit}{required}"
            value = yaml.safe_dump(default, default_flow_style=True, width=160).splitlines()[0]
            yield " "*indent + f"{name}: {value}"

    def options(fields, updates):
        from dataclasses import replace
        return {name:replace(field,default=updates[name]) if name in updates else field
                for name,field in fields.items()}
    fm = module_name == "fm"
    yield f"# PaCS-Q {__version__}. Paths are relative to this file. Replace REQUIRED placeholders."
    for name, fields in (("system", SYSTEM), ("sampling", options(SAMPLING,{"md_length_ps":10.}) if fm else SAMPLING)):
        yield f"{name}:"
        yield from emit(fields, 2)
    yield "engine:"
    yield f"  type: {engine_name}"
    yield from emit(engine.fields, 2)
    for name, fields in engine.sections.items():
        yield f"  {name}:"
        if fm and name == "simulation":
            fields=options(fields,{"ensemble":"NVT", "friction_ps_inverse":2.})
        yield from emit(fields, 4)
    yield "selection:"
    yield f"  type: {module_name}"
    yield f"  objective: {module.objectives[0]}  # Options: {', '.join(module.objectives)}"
    yield from emit(module.fields, 2)
    yield "output:"
    yield from emit(options(OUTPUT,{"trajectory_interval_ps":.2}) if fm else OUTPUT, 2)


def load(path):
    path = Path(path).resolve()
    return configure(read_yaml(path), path.parent)
