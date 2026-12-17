"""Engine schemas and full-system candidate adapters."""
from dataclasses import dataclass
from pathlib import Path
import re
import shutil
import subprocess

import numpy as np
import parmed

from .geometry import State
from .schema import Field, NUMBER


@dataclass(frozen=True)
class Engine:
    cls: type
    fields: dict
    sections: dict
    dependencies: tuple = ()


ENGINES = {}


def engine(name, fields, sections=None, dependencies=()):
    def decorate(cls):
        ENGINES[name] = Engine(cls, fields, sections or {}, dependencies)
        return cls
    return decorate


SEED = Field(int, "Base deterministic candidate seed", 20261201, lower=1)
SIMULATION = {
    "ensemble": Field(str, "Physical ensemble", "NPT", choices=("NVE", "NVT", "NPT")),
    "timestep_fs": Field(NUMBER, "Integration step", 2.0, "fs", lower=0.001),
    "temperature_K": Field(NUMBER, "Temperature or thermal-velocity initialization", 300., "K", lower=0.01),
    "friction_ps_inverse": Field(NUMBER, "Langevin friction", 1., "ps^-1", lower=0.00001),
    "integrator": Field(str, "Use Verlet for NVE and Langevin for NVT/NPT", "langevin_middle",
                        choices=("langevin_middle", "langevin", "verlet")),
    "constraints": Field(str, "Bond constraints", "HBonds", choices=("none", "HBonds", "AllBonds", "HAngles")),
    "context_box": Field(str, "Initial Context box definition before applying the parent box",
                         "topology", choices=("topology", "state")),
    "rigid_water": Field(bool, "Constrain water geometry", True),
    "constraint_tolerance": Field(NUMBER, "Relative constraint tolerance", 1e-5, lower=1e-10),
    "nonbonded_method": Field(str, "Electrostatic treatment", "PME",
                              choices=("PME", "Ewald", "LJPME", "CutoffPeriodic", "CutoffNonPeriodic", "NoCutoff")),
    "nonbonded_cutoff_nm": Field(NUMBER, "Nonbonded cutoff", 1.0, "nm", lower=0.001),
    "ewald_error_tolerance": Field(NUMBER, "Ewald relative error tolerance", 0.0005, lower=1e-10),
    "pressure_bar": Field(NUMBER, "NPT target pressure", None, "bar", lower=0.01),
    "barostat_interval_steps": Field(int, "NPT barostat interval", None, "steps", lower=1),
    "hydrogen_mass_amu": Field(NUMBER, "Optional hydrogen mass repartitioning", None, "amu", lower=1.),
    "initial_velocities": Field(str, "Cycle-zero source velocities", "input", choices=("input", "thermal")),
    "candidate_velocities": Field(str, "Velocity initialization for each candidate (also after resume)",
                                  "thermal", choices=("input", "thermal")),
    "minimize_first_cycle": Field(bool, "Minimize each first-cycle candidate before MD", False)
}
PLATFORM = {
    "name": Field(str, "OpenMM platform (auto uses OpenMM priority)", "auto"),
    "device_index": Field(str, "GPU device index", None),
    "precision": Field(str, "GPU precision", None, choices=("single", "mixed", "double")),
    "deterministic_forces": Field(bool, "CUDA deterministic force reductions", None),
    "cpu_threads": Field(int, "OpenMM CPU thread count", None, lower=1)
}


def box_dimensions(box):
    return parmed.geometry.box_vectors_to_lengths_and_angles(*box)


def dimensions_box(lengths, angles):
    from MDAnalysis.lib.mdamath import triclinic_vectors
    return triclinic_vectors(np.r_[lengths, angles], dtype=np.float64)


def amber_state(path):
    rst = parmed.amber.Rst7.open(str(path))
    box = None if rst.box is None else dimensions_box(rst.box[:3], rst.box[3:])
    return State(rst.coordinates.reshape(-1, 3), rst.velocities if rst.vels is not None else None, box)


def load_initial(path):
    if Path(path).suffix != ".npz":
        return amber_state(path)
    with np.load(path) as a:
        if "positions_nm" in a:
            return State(a["positions_nm"] * 10,
                         a["velocities_nm_ps"] * 10 if "velocities_nm_ps" in a else None,
                         a["box_nm"] * 10 if "box_nm" in a else None)
        return State(a["positions_A"], a["velocities_A_ps"] if "velocities_A_ps" in a else None,
                     a["box_A"] if "box_A" in a else None)


def count_steps(duration, dt):
    steps = duration / dt
    if not np.isclose(steps, round(steps), rtol=0, atol=1e-8) or steps < 1:
        raise ValueError("Duration/reporting interval must be a positive integer number of integration steps")
    return round(steps)


@engine("openmm", {"random_seed": SEED}, {"simulation": SIMULATION, "platform": PLATFORM}, ("openmm",))
class OpenMM:
    def __init__(self, cfg, system, parent):
        import openmm as mm
        from openmm import app, unit as u

        self.mm, self.app, self.u = mm, app, u
        self.cfg, self.s = cfg, cfg["engine"]["simulation"]
        p = cfg["engine"]["platform"]
        self.dt = self.s["timestep_fs"] / 1000.
        self.nsteps = count_steps(cfg["sampling"]["md_length_ps"], self.dt)
        self.stride = count_steps(cfg["output"]["trajectory_interval_ps"], self.dt)
        self.energy_stride = self.reporting_steps("energy_interval_ps")
        self.check_stride = self.reporting_steps("checkpoint_interval_ps")
        if self.nsteps % self.stride:
            raise ValueError("Trajectory interval must evenly divide the candidate duration")
        periodic = self.s["nonbonded_method"] in ("PME", "Ewald", "LJPME", "CutoffPeriodic")
        if self.s["constraints"] == "none" and self.s["hydrogen_mass_amu"] is None and self.s["timestep_fs"] > 2:
            raise ValueError("Unconstrained integration above 2 fs requires a validated hydrogen model")
        if periodic and parent.box is None:
            raise ValueError("Periodic OpenMM methods require input box vectors")
        if periodic and 2*self.s["nonbonded_cutoff_nm"] >= min(np.diag(parent.box))/10:
            raise ValueError("Periodic box is too small for the requested cutoff")
        if self.s["ensemble"] == "NPT" and not periodic:
            raise ValueError("NPT requires periodic nonbonded treatment")
        if self.s["constraint_tolerance"] >= 1 or self.s["ewald_error_tolerance"] >= 1:
            raise ValueError("OpenMM relative tolerances must be less than one")
        if self.s["candidate_velocities"] == "input" and parent.v is None and self.s["initial_velocities"] == "input":
            raise ValueError("Candidate velocity policy requires initial velocities")
        self.platform = None if p["name"] == "auto" else mm.Platform.getPlatformByName(p["name"])
        props = {"DeviceIndex": p["device_index"], "Precision": p["precision"],
                 "DeterministicForces": (None if p["deterministic_forces"] is None else
                                         str(p["deterministic_forces"]).lower()),
                 "Threads": None if p["cpu_threads"] is None else str(p["cpu_threads"])}
        self.properties = {key: value for key, value in props.items() if value is not None}
        if self.properties and (self.platform is None or set(self.properties) - set(self.platform.getPropertyNames())):
            raise ValueError("Platform properties are unsupported by the requested OpenMM platform")
        topology = app.AmberPrmtopFile(str(system.path))
        if parent.box is not None and (self.s["context_box"] == "state" or
                                       topology.topology.getPeriodicBoxVectors() is None):
            topology.topology.setPeriodicBoxVectors(self.vectors(parent.box))
        self.topology = topology.topology
        opts = {"nonbondedMethod": getattr(app, self.s["nonbonded_method"]),
                "nonbondedCutoff": self.s["nonbonded_cutoff_nm"] * u.nanometer,
                "constraints": None if self.s["constraints"] == "none" else getattr(app, self.s["constraints"]),
                "rigidWater": self.s["rigid_water"], "ewaldErrorTolerance": self.s["ewald_error_tolerance"]}
        if self.s["hydrogen_mass_amu"] is not None:
            opts["hydrogenMass"] = self.s["hydrogen_mass_amu"] * u.amu
        self.system = topology.createSystem(**opts)

    def reporting_steps(self, name):
        value = self.cfg["output"][name]
        return count_steps(value, self.dt) if value is not None else None

    def vectors(self, box):
        if box is None:
            return None
        return tuple(self.mm.Vec3(*vector)*self.u.angstrom for vector in box)

    def create_simulation(self, parent, seed):
        mm, u, s = self.mm, self.u, self.s
        system = self.system
        if s["ensemble"] == "NPT":
            system = mm.XmlSerializer.clone(system)
            barostat = mm.MonteCarloBarostat(s["pressure_bar"]*u.bar, s["temperature_K"]*u.kelvin,
                                            s["barostat_interval_steps"])
            barostat.setRandomNumberSeed(seed)
            system.addForce(barostat)
        if s["integrator"] == "verlet":
            integrator = mm.VerletIntegrator(self.dt*u.picosecond)
        else:
            cls = mm.LangevinMiddleIntegrator if s["integrator"] == "langevin_middle" else mm.LangevinIntegrator
            integrator = cls(s["temperature_K"]*u.kelvin, s["friction_ps_inverse"]/u.picosecond,
                             self.dt*u.picosecond)
            integrator.setRandomNumberSeed(seed)
        integrator.setConstraintTolerance(s["constraint_tolerance"])
        sim = self.app.Simulation(self.topology, system, integrator, self.platform, self.properties or None)
        if parent.box is not None:
            sim.context.setPeriodicBoxVectors(*self.vectors(parent.box))
        sim.context.setPositions(parent.x*u.angstrom)
        return sim

    def initial(self, state, seed):
        if self.s["initial_velocities"] == "input":
            return state
        sim = self.create_simulation(state, seed)
        sim.context.setVelocitiesToTemperature(self.s["temperature_K"]*self.u.kelvin, seed)
        return self.snapshot(sim, state.box is not None)

    def snapshot(self, sim, periodic):
        u = self.u
        s = sim.context.getState(positions=True, velocities=True, enforcePeriodicBox=False)
        return State(s.getPositions(asNumpy=True).value_in_unit(u.angstrom),
                     s.getVelocities(asNumpy=True).value_in_unit(u.angstrom/u.picosecond),
                     s.getPeriodicBoxVectors(asNumpy=True).value_in_unit(u.angstrom) if periodic else None)

    def candidate(self, parent, seed, scratch, cycle):
        u = self.u
        sim = self.create_simulation(parent, seed)
        if self.s["candidate_velocities"] == "thermal":
            sim.context.setVelocitiesToTemperature(self.s["temperature_K"]*u.kelvin, seed)
        else:
            sim.context.setVelocities(parent.v*u.angstrom/u.picosecond)
        if cycle == 1 and self.s["minimize_first_cycle"]:
            sim.minimizeEnergy()
        if self.energy_stride is not None:
            sim.reporters.append(self.app.StateDataReporter(str(scratch/"energy.csv"), self.energy_stride,
                                                           step=True, potentialEnergy=True, temperature=True))
        if self.check_stride is not None:
            sim.reporters.append(self.app.CheckpointReporter(str(scratch/"candidate.chk"), self.check_stride))
        for _ in range(0, self.nsteps, self.stride):
            sim.step(self.stride)
            yield self.snapshot(sim, parent.box is not None)


AMBER_FIELDS = {
    "executable": Field(str, "Native AMBER executable", "pmemd.cuda"),
    "md_input": Field(str, "Native AMBER input containing &cntrl", path=True),
    "launcher": Field(list, "Optional command prefix, e.g. [mpirun, -np, '24']", []),
    "options": Field(list, "Additional engine arguments", []),
    "random_seed": SEED,
    "auxiliary_inputs": Field(list, "Files staged unchanged alongside the native input", [])
}


@engine("qmmm", {**AMBER_FIELDS, "executable": Field(str, "Native QM/MM executable", "sander.MPI"),
                 "launcher": Field(list, "Native MPI launcher", ["mpirun", "-np", "24"]),
                 "orca_template": Field(str, "Experimental external-QM ORCA template", None, path=True)})
@engine("amber", AMBER_FIELDS)
class Amber:
    def __init__(self, cfg, system, parent):
        self.engine, self.system = cfg["engine"], system
        execution = self.engine["executable"]
        if not shutil.which(execution):
            raise ValueError(f"AMBER executable unavailable: {execution}")
        self.executable = str(Path(shutil.which(execution)).resolve())
        for key in ("launcher", "options"):
            if not all(isinstance(x, str) and x for x in self.engine[key]):
                raise ValueError(f"{key} must contain only nonempty strings")
        if self.engine["launcher"] and not shutil.which(self.engine["launcher"][0]):
            raise ValueError("Native AMBER launcher unavailable")
        self.text = Path(self.engine["md_input"]).read_text()
        match = re.search(r"(&cntrl\b)(.*?)(^\s*/|&end\b|/\s*$)", self.text, re.I | re.S | re.M)
        if not match:
            raise ValueError("No supported &cntrl namelist in AMBER input")
        self.match = match
        self.control = re.sub(r"!.*", "", match[2])
        steps, dt, stride = (self.parameter("nstlim", 1, int), self.parameter("dt", .001, float),
                             self.parameter("ntwx", 0, int))
        self.dt, self.nsteps, self.stride = dt, steps, stride
        if steps <= 0 or dt <= 0 or stride <= 0 or steps % stride or self.parameter("imin", 0, int):
            raise ValueError("Native input must use MD and a positive ntwx dividing nstlim")
        if self.parameter("ntwprt", 0, int) not in (0, system.n):
            raise ValueError("Full-system coordinates and velocities are required (ntwprt)")
        if self.parameter("irest", 0, int) and parent.v is None:
            raise ValueError("AMBER irest requires input velocities")
        for configured, native in ((cfg["sampling"]["md_length_ps"], dt*steps),
                                   (cfg["output"]["trajectory_interval_ps"], dt*stride)):
            if not np.isclose(configured, native, rtol=0, atol=1e-9):
                raise ValueError("YAML duration and trajectory interval must equal native nstlim*dt and ntwx*dt")
        if any(cfg["output"][key] is not None for key in ("energy_interval_ps", "checkpoint_interval_ps")):
            raise ValueError("Native AMBER reporting intervals belong in the AMBER input")

    def parameter(self, key, default, cast):
        match = re.search(rf"\b{key}\s*=\s*([^,\s]+)", self.control, re.I)
        return cast(match[1].lower().replace("d", "e")) if match else default

    def initial(self, state, seed):
        return state

    def candidate(self, parent, seed, scratch, cycle):
        from netCDF4 import Dataset
        rst = parmed.amber.Rst7(natom=self.system.n)
        rst.coordinates = parent.x[None, ...]
        if parent.v is not None:
            rst.vels = parent.v.copy()
        if parent.box is not None:
            lengths, angles = box_dimensions(parent.box)
            rst.box = np.r_[lengths.value_in_unit(parmed.unit.angstrom), angles.value_in_unit(parmed.unit.degree)]
        rst.write(str(scratch/"parent.rst7"))
        for source in self.engine["auxiliary_inputs"]:
            shutil.copyfile(source, scratch/Path(source).name)
        if template := self.engine.get("orca_template"):
            shutil.copyfile(template, scratch/"orc_job.tpl")
        replacements = {"ig": seed, "ioutfm": 1, "ntwv": -1}
        control = self.control
        for name, value in replacements.items():
            pattern = rf"(?i)\b{name}\s*=\s*[^,\s]+"
            if re.search(pattern, control):
                control = re.sub(pattern, f"{name}={value}", control)
            else:
                control = f"\n {name}={value}," + control
        (scratch/"md.in").write_text(self.text[:self.match.start(2)] + control + self.text[self.match.end(2):])
        cmd = [*self.engine["launcher"], self.executable, "-O", "-i", "md.in", "-o", "md.out",
               "-ref", "parent.rst7", "-c", "parent.rst7", "-p", str(self.system.path), "-r", "final.rst7",
               "-x", "candidate.nc", *self.engine["options"]]
        with (scratch/"engine.log").open("w") as log:
            subprocess.run(cmd, cwd=scratch, stdout=log, stderr=subprocess.STDOUT, check=True)
        with Dataset(scratch/"candidate.nc") as nc:
            if "velocities" not in nc.variables or len(nc["coordinates"]) != self.nsteps // self.stride:
                raise ValueError("Native candidate lacks full velocity snapshots or has unexpected frame count")
            units = nc["velocities"].getncattr("units")
            if units != "angstrom/picosecond":
                raise ValueError(f"Unexpected native velocity unit {units}")
            for frame in range(len(nc["coordinates"])):
                box = None
                if "cell_lengths" in nc.variables:
                    box = dimensions_box(nc["cell_lengths"][frame], nc["cell_angles"][frame])
                yield State(np.asarray(nc["coordinates"][frame], float),
                            np.asarray(nc["velocities"][frame], float), box)
