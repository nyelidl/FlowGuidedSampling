"""Thin command-line adapters for YAML and historical flags."""
import argparse
from importlib.resources import files
import json
from pathlib import Path
import sys

import yaml

from .config import ENGINES, MODULES, configure, load, template
from .runner import run, setup
from .schema import REQUIRED, read_yaml
from . import __version__, tools


def legacy_file(base, path, extensions):
    if path is not None:
        return str((base/path).resolve())
    options = sorted(p for p in base.iterdir() if p.is_file() and p.suffix in extensions)
    if len(options) != 1:
        raise ValueError(f"Specify an input path explicitly; found {len(options)} matching {extensions}")
    return str(options[0])


def legacy(args, entry, base):
    # Native run lengths come from the historical input file.
    qm = entry == "pacs_q"
    if qm and bool(args.exqm) != bool(args.exq):
        raise ValueError("Experimental EXQM requires --exqm and -e TEMPLATE")
    if args.cyc is None or args.candi is None or args.sel is None:
        raise ValueError("Legacy mode requires -cy, -cd, and -s")
    engine = "qmmm" if qm else args.eng.lower()
    if engine not in ("qmmm", "amber", "openmm"):
        raise ValueError("Legacy -e supports only AMBER and OpenMM for pacs_q_md")
    out = {"directory": args.dir or "MDrun"}
    simulation = {"ensemble": "NPT", "context_box": "state"}
    raw = {"system": {"topology": legacy_file(base, args.top, (".top", ".prmtop", ".parm7")),
                      "coordinates": legacy_file(base, args.crd, (".crd", ".rst", ".rst7", ".inpcrd"))},
           "sampling": {"cycles": args.cyc, "candidates": args.candi},
           "engine": {"type": engine}, "output": out}
    if args.ref:
        raw["selection"] = {"type": "rmsd", "group": args.sel, "reference": args.ref, "periodic": False}
    else:
        if qm or not args.sel2:
            raise ValueError("Supply -r for RMSD or -s2 for classical Distance")
        raw["selection"] = {"type": "distance", "group1": args.sel, "group2": args.sel2,
                            "objective": "minimize" if args.set == "b" else "maximize", "periodic": False}
    if engine == "openmm":
        flat = read_yaml(base/args.cfg) if args.cfg else {}
        mapping = {"temperature": "temperature_K", "pressure": "pressure_bar", "timestep": "timestep_fs",
                   "friction": "friction_ps_inverse"}
        unknown = flat.keys() - (mapping.keys() | {"steps", "traj_interval"})
        if unknown:
            raise ValueError(f"Unknown legacy -cf values: {sorted(unknown)}")
        simulation.update({mapping[k]: float(flat[k]) for k in mapping if k in flat})
        dt = simulation.get("timestep_fs", 2.0)/1000
        out["trajectory_interval_ps"] = int(flat.get("traj_interval", 1000))*dt
        raw["sampling"]["md_length_ps"] = int(flat.get("steps", 50000))*dt
        raw["engine"]["simulation"] = simulation
    else:
        native = args.qms if qm else args.mds
        if qm and args.exqm:
            if Path(args.exq).name != "orc_job.tpl":
                # Reuse the native ORCA template name expected by sander.
                raw["engine"]["orca_template"] = args.exq
            raw["engine"].update(executable="sander", launcher=[])
            if "orca_template" not in raw["engine"]:
                raw["engine"]["auxiliary_inputs"] = [args.exq]
        if native is None:
            default = "md.in" if not qm else "exqm.in" if args.exqm else "qmmm.in"
            native = str(files("pacsq").joinpath("native", default))
        raw["engine"]["md_input"] = native
        import re
        body = re.split(r"&cntrl", (base/native).read_text(), maxsplit=1, flags=re.I)
        if len(body) != 2:
            raise ValueError("No &cntrl in native input")
        control = re.sub(r"!.*", "", body[1].split("/")[0])
        def value(key, default, cast):
            m = re.search(rf"\b{key}\s*=\s*([^,\s]+)", control, re.I)
            return cast(m[1].lower().replace("d", "e")) if m else default
        dt = value("dt", .001, float)
        raw["sampling"]["md_length_ps"] = dt*value("nstlim", 1, int)
        out["trajectory_interval_ps"] = dt*value("ntwx", 0, int)
    return raw


def sampling(entry, argv=None):
    p = argparse.ArgumentParser(prog=entry, description=f"PaCS-Q {__version__} | Selection-based enhanced molecular sampling")
    p.add_argument("--version", action="version", version=f"PaCS-Q {__version__}")
    p.add_argument("--config", type=Path, help="Full modular YAML configuration")
    p.add_argument("--resume", action="store_true", help="Resume/extend to the configured total cycle count")
    p.add_argument("--rerun", action="store_true", help="Legacy extension by -cy additional cycles")
    p.add_argument("-cy", "--cyc", type=int)
    p.add_argument("-cd", "--candi", type=int)
    p.add_argument("-p", "--top")
    p.add_argument("-c", "--crd")
    p.add_argument("-r", "--ref")
    p.add_argument("-s", "--sel")
    p.add_argument("-d", "--dir")
    p.add_argument("-l", "--loc", type=Path)
    if entry == "pacs_q":
        p.add_argument("-qm", "--qms")
        p.add_argument("-e", "--exq")
        p.add_argument("--exqm", action="store_true")
    else:
        p.add_argument("-s2", "--sel2")
        p.add_argument("-m", "--set", choices=("b", "u"))
        p.add_argument("-md", "--mds")
        p.add_argument("-e", "--eng")
        p.add_argument("-cf", "--cfg", help="Legacy flat JSON/YAML OpenMM settings")
    args = p.parse_args(argv)
    try:
        if args.resume and args.rerun:
            raise ValueError("Choose --resume or --rerun")
        if args.rerun and (args.cyc is None or args.cyc < 1):
            raise ValueError("--rerun requires a positive -cy extension")
        if args.config is None:
            if entry == "pacs_q_fm":
                raise ValueError("FM selection requires --config")
            if entry != "pacs_q":
                args.eng = args.eng or "AMBER"
            base = (args.loc or Path.cwd()).resolve()
            raw = legacy(args, entry, base)
        else:
            base = args.config.resolve().parent
            raw = read_yaml(args.config)
            if any(getattr(args, key, None) for key in ("loc", "ref", "sel", "sel2", "set", "mds",
                                                         "eng", "cfg", "qms", "exq", "exqm")):
                raise ValueError("Use YAML for selections, engine, and base paths when providing --config")
            for section, key, value in (("sampling", "cycles", args.cyc), ("sampling", "candidates", args.candi),
                                         ("system", "topology", args.top), ("system", "coordinates", args.crd),
                                         ("output", "directory", args.dir)):
                if value is not None:
                    raw.setdefault(section, {})[key] = value
        cfg = configure(raw, base)
        if (entry == "pacs_q_fm") != (cfg["selection"]["type"] == "fm"):
            raise ValueError("Use pacs_q_fm exclusively for FM projection")
        if entry == "pacs_q_md" and cfg["engine"]["type"] == "qmmm":
            raise ValueError("Use pacs_q for QM/MM")
        print(f"PaCS-Q {__version__} | {entry}", flush=True)
        output = run(cfg, entry, args.resume or args.rerun, args.cyc if args.rerun else None)
        print(output)
    except (ValueError, RuntimeError, OSError, KeyError, TypeError, yaml.YAMLError) as error:
        p.exit(2, f"{entry}: {error}\n")


def qmmm():
    sampling("pacs_q")


def classical():
    sampling("pacs_q_md")


def fm():
    sampling("pacs_q_fm")


def tool(argv=None):
    p = argparse.ArgumentParser(prog="pacs_q_tool", description=f"PaCS-Q {__version__}")
    p.add_argument("--version", action="version", version=f"PaCS-Q {__version__}")
    sub = p.add_subparsers(dest="action", required=True)
    sub.add_parser("list")
    info = sub.add_parser("info")
    info.add_argument("selection", choices=sorted(MODULES))
    init = sub.add_parser("init")
    init.add_argument("selection", choices=sorted(MODULES))
    init.add_argument("--engine", choices=sorted(ENGINES), default="openmm")
    init.add_argument("-o", "--output", type=Path)
    init.add_argument("--force", action="store_true")
    check = sub.add_parser("check")
    check.add_argument("config", type=Path)
    prepare = sub.add_parser("prepare")
    prepare.add_argument("selection", choices=("fm",))
    prepare.add_argument("--config", required=True, type=Path)
    for name in ("status", "clean", "merge", "vmd"):
        cmd = sub.add_parser(name)
        cmd.add_argument("--run-dir", type=Path, default=Path.cwd())
        if name == "clean":
            cmd.add_argument("--dry-run", action="store_true")
        if name == "merge":
            cmd.add_argument("--strip-water", action="store_true")
            cmd.add_argument("--strip-ions", action="store_true")
            cmd.add_argument("--removable-ion", action="append")
            cmd.add_argument("--initial", type=Path, help="Explicit legacy initial AMBER restart")
    args = p.parse_args(argv)
    try:
        if args.action == "list":
            for name, descriptor in MODULES.items():
                print(f"{name:17} {descriptor.description}")
        elif args.action == "info":
            module = MODULES[args.selection]
            print(module.description)
            print(f"Objectives: {', '.join(module.objectives)}; score unit: {module.units}")
            print(f"Engines: {', '.join(module.engines)}; extra dependencies: {', '.join(module.dependencies) or 'none'}")
            for name, field in module.fields.items():
                kinds = field.kind if isinstance(field.kind, tuple) else (field.kind,)
                default = "(required)" if field.default is REQUIRED else f"(default {field.default!r})"
                restrictions = (f"; options: {field.choices}" if field.choices else
                                f"; minimum: {field.lower}" if field.lower is not None else "")
                print(f"  {name}: {' | '.join(typ.__name__ for typ in kinds)} {default} {field.unit}"
                      f" — {field.description}{restrictions}")
        elif args.action == "init":
            target = args.output or Path(args.selection+".yaml")
            body = "\n".join(template(args.selection, args.engine)) + "\n"
            with target.open("w" if args.force else "x", encoding="utf-8") as stream:
                stream.write(body)
            print(target)
        elif args.action in ("check", "prepare"):
            cfg=load(args.config)
            if args.action=="prepare" and cfg["selection"]["type"]!="fm":
                raise ValueError("prepare fm requires selection.type: fm")
            _,_,_,_,selection,_=setup(cfg)
            print("Configuration and molecular inputs validated.")
            if args.action=="prepare":
                metadata=selection.provenance.get("fm_preparation_metadata")
                print(f"{'Reused' if selection.cache_hit else 'Prepared'} FM cache: {metadata}"
                      if metadata else "Explicit FM graph/mapping validated.")
        else:
            root = args.run_dir.resolve()
            if args.action == "status":
                print(json.dumps(tools.status(root), indent=2))
            elif args.action == "clean":
                print("\n".join(tools.clean(root, args.dry_run)) or "No committed scratch artifacts to remove.")
            elif args.action == "merge":
                print(tools.merge(root, args.strip_water, args.strip_ions, args.removable_ion, args.initial))
            else:
                print(tools.vmd(root))
    except (ValueError, OSError, RuntimeError, KeyError, TypeError, yaml.YAMLError) as error:
        p.exit(2, f"pacs_q_tool: {error}\n")
