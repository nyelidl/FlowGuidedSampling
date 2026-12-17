
import MDAnalysis as mda
import numpy as np
import pytest
import yaml

from pacsq.cli import sampling, tool
from pacsq.config import load
from pacsq.engines import load_initial
from pacsq.geometry import MolecularSystem, State
from pacsq.io import read_json
from pacsq.runner import run, setup
from pacsq.selection import MODULES, ranking
from pacsq import tools


@pytest.fixture
def input_system(tmp_path):
    import openmm
    from openmm import app, unit
    import parmed

    top = app.Topology()
    chain = top.addChain()
    protein = top.addResidue("ALA", chain)
    water = top.addResidue("HOH", chain)
    atoms = [top.addAtom(n, z, protein) for n, z in
             zip(["N", "CA", "C"], [app.element.nitrogen, app.element.carbon, app.element.carbon])]
    atoms += [top.addAtom(n, z, water) for n, z in zip(
        ("O", "H1", "H2"), (app.element.oxygen, app.element.hydrogen, app.element.hydrogen))]
    sys = openmm.System()
    xyz_A = np.array([[0., 0., 0.], [1.45, 0, 0], [2.2, 1.3, 0], [5, 5, 5], [5.9572, 5, 5], [4.76, 5.9267, 5]])
    nonbonded = openmm.NonbondedForce()
    bonds = openmm.HarmonicBondForce()
    for atom in atoms:
        sys.addParticle(atom.element.mass)
        nonbonded.addParticle(0., 0.3, 0.01)
    for i, j in [(0, 1), (1, 2), (3, 4), (3, 5)]:
        top.addBond(atoms[i], atoms[j])
        bonds.addBond(i, j, np.linalg.norm(xyz_A[i]-xyz_A[j])/10, 100000)
        nonbonded.addException(i, j, 0, 1, 0)
    nonbonded.addException(0, 2, 0, 1, 0)
    nonbonded.addException(4, 5, 0, 1, 0)
    for obj in (nonbonded, bonds):
        sys.addForce(obj)
    system = parmed.openmm.load_topology(top, sys, xyz=xyz_A)
    system.box = [30., 30., 30., 90, 90, 90]
    system.save(str(tmp_path/"system.prmtop"), overwrite=True)
    system.save(str(tmp_path/"ref.pdb"), overwrite=True)
    np.savez(tmp_path/"init.npz", positions_A=xyz_A, velocities_A_ps=np.zeros_like(xyz_A), box_A=np.eye(3)*30)
    return tmp_path


def settings(path):
    return {
        "system": {"topology": "system.prmtop", "coordinates": "init.npz"},
        "sampling": {"cycles": 1, "candidates": 2, "md_length_ps": 0.008},
        "engine": {"type": "openmm", "simulation": {"ensemble": "NVT", "nonbonded_method": "CutoffPeriodic"},
                   "platform": {"name": "Reference"}},
        "selection": {"type": "distance", "group1": [0, 1, 2], "group2": [3, 4, 5]},
        "output": {"trajectory_interval_ps": .002, "strip_water": True},
    }


def put(root, raw):
    path = root/"settings.yaml"
    path.write_text(yaml.safe_dump(raw))
    return path


def test_geometry(input_system):
    root = input_system
    s = MolecularSystem(root/"system.prmtop")
    state = load_initial(root/"init.npz")
    assert list(s.select(":ALA")) == [0, 1, 2]
    assert ranking([2, 1], "minimize").argmin() == 1
    assert ranking([2, 1], "maximize").argmin() == 0
    assert ranking([355, 10], "target", 0, 360).argmin() == 0
    raw = settings(root)
    for config, expect in [
        ({"type": "contact", "group1": [0, 1, 2], "group2": [0, 1, 2], "cutoff_A": 2}, 2),
        ({"type": "rmsd", "group": [0, 1, 2], "reference": "ref.pdb"}, 0),
        ({"type": "rg", "group": [0, 1], "center": "geometry"}, .725),
        ({"type": "sasa", "group": [0], "occluders": [0]}, 4*np.pi*(1.55+1.4)**2),
        ({"type": "distance", "group1": [0], "group2": [1]}, 1.45),
    ]:
        raw["selection"] = config
        cfg = load(put(root, raw))["selection"]
        select = MODULES[cfg["type"]].cls(s, cfg)
        assert select.evaluate(state) == pytest.approx(expect, abs=1e-5)
    raw["selection"] = {"type": "signed_distance", "group": [3], "reference_point_A": [0, 0, 0]}
    cfg = load(put(root, raw))["selection"]
    select = MODULES["signed_distance"].cls(s, cfg)
    state.x[3, 2] = 3
    select.begin_cycle(state)
    select.begin_candidate()
    values = []
    for z in [3, 1, 0, 29, 27, 24, 19, 14]:
        state.x[3, 2] = z
        values.append(select.evaluate(state))
    assert values == pytest.approx([3, 1, 0, -1, -3, -6, -11, -16])
    select.commit(select.checkpoint())
    select.begin_cycle(state)
    select.begin_candidate()
    state.x[3, 2] = 12
    assert select.evaluate(state) == pytest.approx(-18)


def test_openmm_outputs_and_resume(input_system):
    raw = settings(input_system)
    config = put(input_system, raw)
    cfg = load(config)
    _, parent, engine, _, _, _ = setup(cfg)
    sim = engine.create_simulation(parent, 189)
    assert sim.integrator.getRandomNumberSeed() == 189
    assert sim.integrator.getFriction() / (1/engine.u.picosecond) == 1
    assert sim.integrator.getStepSize().value_in_unit(engine.u.femtosecond) == 2
    assert sim.system.getNumConstraints() == 2
    assert not any(isinstance(f, engine.mm.MonteCarloBarostat) for f in sim.system.getForces())
    del sim
    sampling("pacs_q_md", ["--config", str(config)])
    raw["sampling"]["cycles"] = 2
    cfg = load(put(input_system, raw))
    root = run(cfg, resume=True)
    assert tools.status(root)["completed_cycles"] == 2
    assert [line.split()[0] for line in (root/"progress.dat").read_text().splitlines()[1:]] == ["0", "1", "2"]
    records = [read_json(root/"cycles"/f"{i:06d}"/"cycle.json") for i in (1, 2)]
    restart = load_initial(root/"cycles/000002/selected_restart.npz")
    assert restart.x.shape == restart.v.shape == (6, 3)
    assert restart.box.shape == (3, 3)
    artifact = tools.merge(root, strip_water=True)
    u = mda.Universe(str(artifact.parent/"merged_topology.pdb"), str(artifact))
    assert u.atoms.n_atoms == 3
    assert u.trajectory.n_frames == 1 + sum(r["frame"] for r in records)
    assert np.allclose(u.trajectory[0].positions, parent.x[:3])
    assert np.allclose(u.trajectory[-1].positions, restart.x[:3], atol=1e-5)
    assert "merged_topology.pdb" in tools.vmd(root).read_text()
    assert tools.clean(root, True) == tools.clean(root, False) == []


def test_configuration(input_system):
    raw = settings(input_system)
    cfg = put(input_system, raw)
    tool(["check", str(cfg)])
    for name in MODULES:
        path = input_system/f"{name}.yaml"
        tool(["init", name, "-o", str(path)])
        assert yaml.safe_load(path.read_text())["selection"]["type"] == name
        with pytest.raises(SystemExit):
            tool(["init", name, "-o", str(path)])
    raw["engine"]["simulation"]["pressure_bar"] = 1
    with pytest.raises(ValueError, match="only to NPT"):
        load(put(input_system, raw))
    raw["engine"]["simulation"].update({"pressure_bar": None, "typo": 2})
    with pytest.raises(ValueError, match="unknown"):
        load(put(input_system, raw))


def test_legacy_flags_openmm(input_system):
    raw = settings(input_system)
    cfg = input_system/"legacy.json"
    cfg.write_text('{"steps": 4, "traj_interval": 1}')
    sampling("pacs_q_md", ["-cy", "1", "-cd", "1", "-e", "OpenMM", "-cf", str(cfg), "-p", "system.prmtop",
                           "-c", "init.npz", "-s", "index 0", "-s2", "index 3", "-m", "u",
                           "-l", str(input_system)])
    root = input_system/"MDrun"
    assert tools.status(root)["completed_cycles"] == 1
    vals = np.loadtxt(root/"progress.dat")
    assert vals[0, 2] == pytest.approx(np.sqrt(75))
    assert not list(input_system.glob("*.sh"))
    sampling("pacs_q_md", ["--rerun", "-cy", "1", "-cd", "1", "-e", "OpenMM", "-cf", str(cfg),
                           "-p", "system.prmtop", "-c", "init.npz", "-s", "index 0", "-s2", "index 3",
                           "-m", "u", "-l", str(input_system)])
    assert tools.status(root)["completed_cycles"] == 2


def test_external_adapter(input_system):
    import os
    import parmed
    executable = os.environ.get("PACSQ_TEST_AMBER")
    qmmm = os.environ.get("PACSQ_TEST_QMMM")
    if not executable or not qmmm:
        pytest.skip("Set PACSQ_TEST_AMBER and PACSQ_TEST_QMMM for native executable smoke tests")
    init = load_initial(input_system/"init.npz")
    reference = parmed.amber.Rst7(natom=len(init.x))
    reference.coordinates = init.x[None, ...]
    reference.vels = init.v
    reference.box = [30., 30., 30., 90., 90., 90.]
    reference.write(str(input_system/"initial.rst7"))
    for engine_type, binary, entry in (("amber", executable, "pacs_q_md"), ("qmmm", qmmm, "pacs_q")):
        raw = settings(input_system)
        raw["system"]["coordinates"] = "initial.rst7"
        raw["sampling"] = {"cycles": 2, "candidates": 1, "md_length_ps": .004}
        raw["output"].update({"directory": engine_type, "trajectory_interval_ps": .002})
        raw["selection"] = {"type": "rmsd", "group": [0, 1, 2], "reference": "ref.pdb"}
        q = engine_type == "qmmm"
        native = input_system/(engine_type+".in")
        # Run PM3 electrostatic-embedding QM/MM with the water in the QM region.
        native.write_text("Native 2-step smoke\n&cntrl\n"
                          f" imin=0, ntx=1, irest=0, nstlim=2, dt=0.002, ntwx=1, ntpr=1, ntb={0 if q else 1},\n"
                          " ntc=1, ntf=1, ntt=3, temp0=300.0, tempi=300.0, gamma_ln=2.0, cut=9.0,\n"
                          f" ifqnt={int(q)},\n/\n" +
                          ("&qmmm\n qmmask=':2', qmcharge=0, qm_theory='PM3', qmshake=0,\n/\n" if q else ""))
        raw["engine"] = {"type": engine_type, "executable": binary, "launcher": [], "md_input": native.name}
        # Strip the optional box for the nonperiodic QM/MM example.
        if q:
            reference.box = None
            reference.write(str(input_system/"initial.rst7"))
        sampling(entry, ["--config", str(put(input_system, raw))])
        root = input_system/engine_type
        status = tools.status(root)
        assert status["completed_cycles"] == 2
        state = load_initial(root/"cycles/000002/selected_restart.npz")
        assert state.v.shape == (6, 3)
        assert (root/"cycles/000002/logs/candidate-001/md.out").is_file()


def test_interrupt_and_clean(input_system, monkeypatch):
    import pacsq.runner as runner

    cfg = load(put(input_system, settings(input_system)))
    original = runner.progress

    def stop_after_commit(root, initial, records, columns):
        if records:
            raise RuntimeError("interrupted after commit")
        return original(root, initial, records, columns)

    monkeypatch.setattr(runner, "progress", stop_after_commit)
    with pytest.raises(RuntimeError, match="interrupted"):
        run(cfg)
    root = input_system/"results"
    assert tools.status(root)["completed_cycles"] == 1
    scratch = list((root/"scratch").glob("cycle-*"))[0]
    disposable = scratch/"candidate-001/candidate.chk"
    disposable.write_bytes(b"discardable test checkpoint")
    preserved = scratch/"candidate-001/user-file"
    preserved.write_text("preserve")
    assert tools.clean(root, True) == [str(disposable)] and disposable.exists()
    assert tools.clean(root, False) == [str(disposable)] and not disposable.exists()
    assert preserved.exists()
    monkeypatch.setattr(runner, "progress", original)
    run(cfg, resume=True)
    assert np.loadtxt(root/"progress.dat").shape[0] == 2


def test_nve_npt_and_input_velocity(input_system):
    raw = settings(input_system)
    for ensemble, integrator in [("NVE", "verlet"), ("NPT", "langevin_middle")]:
        raw["engine"]["simulation"].update({
            "ensemble": ensemble, "integrator": integrator, "candidate_velocities": "input"
        })
        cfg = load(put(input_system, raw))
        _, state, engine, _, _, _ = setup(cfg)
        sim = engine.create_simulation(state, 322)
        forces = [f for f in sim.system.getForces() if isinstance(f, engine.mm.MonteCarloBarostat)]
        if ensemble == "NPT":
            assert len(forces) == 1 and forces[0].getFrequency() == 25
            assert forces[0].getRandomNumberSeed() == 322
        else:
            assert not forces
        del sim
        first = next(engine.candidate(state, 21, input_system, 1))
        assert first.v is not None and first.box is not None


def test_legacy_lineage(input_system):
    import parmed
    top = input_system/"system.prmtop"
    init = load_initial(input_system/"init.npz")
    reference = parmed.amber.Rst7(natom=len(init.x))
    reference.coordinates = init.x[None, ...]
    reference.box = [30., 30., 30., 90., 90., 90.]
    reference.write(str(input_system/"start.rst7"))
    folder = input_system/"MDrun/0/2"
    folder.mkdir(parents=True)
    u = mda.Universe(str(input_system/"ref.pdb"))
    u.dimensions = [30, 30, 30, 90, 90, 90]
    path = folder/"md0_2.nc"
    with mda.Writer(str(path), len(u.atoms)) as writer:
        for i in range(1, 4):
            u.atoms.positions = init.x + i
            writer.write(u.atoms)
    (input_system/"sum-all.sh").write_text(f"parm {top.name}\ntrajin MDrun/0/2/md0_2.nc 1 2 1\n")
    root = input_system/"MDrun"
    out = tools.merge(root, initial=input_system/"start.rst7")
    output = mda.Universe(str(out.parent/"merged_topology.pdb"), str(out))
    assert len(output.trajectory) == 3
    assert np.allclose(output.trajectory[0].positions, init.x)
    assert np.allclose(output.trajectory[2].positions, init.x + 2)
    assert tools.status(root)["recorded_selected_cycles"] == 1
    with pytest.raises(ValueError, match="unverified"):
        tools.clean(root, True)


def test_seed_protocol():
    from pacsq.runner import seed_for
    cfg = {"sampling": {"seed_protocol": "manuscript", "system_id": "5ti7_7CQ_A_201", "replica": 1},
           "engine": {"random_seed": 20261201}}
    assert seed_for(cfg, 1, 1) == 1603768341
    assert len({seed_for(cfg, cycle, candidate) for cycle in (1, 2) for candidate in range(1, 6)}) == 10


def test_sasa_science(input_system):
    from pacsq.selection import SASA
    s = MolecularSystem(input_system/"system.prmtop")
    x = load_initial(input_system/"init.npz").x
    x[1] = [10, 10, 10]
    x[2] = [13, 10, 10]
    x[3:] = [[10, 12, 10], [10, 12.9572, 10], [10.927, 11.76, 10]]
    cfg = {"group":[1], "occluders":[1], "probe_radius_A":1.4, "sphere_points":16000, "periodic":True}
    radius=3.1
    box=np.eye(3)*30
    state=State(x,None,box)
    area=4*np.pi*radius**2
    assert SASA(s,cfg).evaluate(state)==pytest.approx(area)
    overlap=SASA(s,{**cfg,"occluders":[2]})
    assert set(overlap.occluders)=={1,2}
    assert overlap.evaluate(state)==pytest.approx(area-2*np.pi*radius*(radius-1.5),abs=.11)
    default=SASA(s,{**cfg,"occluders":None})
    explicit=SASA(s,{**cfg,"occluders":"all"})
    assert set(default.occluders)=={0,1,2}
    assert set(explicit.occluders)==set(range(6))
    assert explicit.evaluate(state)<default.evaluate(state)
    for box in (box, np.array([[30,0,0],[7,29,0],[2,3,32.]])):
        shift=x.copy()
        shift[2]+=box[1]
        shift[3:]-=box[2]
        assert explicit.evaluate(State(shift,None,box))==pytest.approx(explicit.evaluate(State(x,None,box)),abs=1e-12)


def test_nearest_lattice_images():
    from itertools import product
    from pacsq.periodic import minimum_image, cutoff_pairs
    rng=np.random.default_rng(794)
    boxes=[np.diag([25.,28.,17.]),np.array([[20,0,0],[9,19,0],[5,6,22.]]),
           np.array([[20,0,0],[34,5,0],[28,11,6.]])]
    offsets=np.array(list(product(range(-14,15),repeat=3)))
    for box in boxes:
        sample=rng.uniform(-2,2,(96,3))@box
        bruteforce=sample[:,None,:]-(np.rint(sample@np.linalg.inv(box))[:,None,:]+offsets[None,:,:])@box
        expected=np.linalg.norm(bruteforce,axis=2).min(1)
        value=minimum_image(sample,box)
        assert np.linalg.norm(value,axis=1)==pytest.approx(expected,abs=1e-10)
        y=sample[:8]
        x=sample[8:16]
        i,j=cutoff_pairs(x,y,7.,box)
        assert set(zip(i,j))==set(map(tuple, np.argwhere(np.linalg.norm(
            minimum_image(y[None,:,:]-x[:,None,:],box),axis=-1)<=7.)))
    with pytest.raises(ValueError, match="periodic box"):
        minimum_image(np.array([1.,3.,2.]),np.diag([1.,1.,1e-9]))


def test_sheet_reference_and_restart():
    from types import SimpleNamespace
    from pacsq.selection import SignedDistance
    sys = SimpleNamespace(root_for_atom=np.arange(4), masses=np.ones(4), select=lambda indices:np.array(indices),
                          whole=lambda x,box:x)
    cfg={"group":[3],"reference":[0,1,2],"reference_point_A":None,
         "axis":[0,0,7],"center":"mass","periodic":True}
    def configuration(height,phase,scale=1.,skew=0.):
        box=np.array([[20.,0,0],[skew,18.,0],[2*skew,0,20*scale]])
        x=np.array([[.05,.12,phase-.01],[.36,.55,phase],[.71,.73,phase+.01],[.49,.19,height]])
        return State(np.mod(x,1.) @ box,None,box)
    for skew in (0,8):
        module=SignedDistance(sys,cfg)
        parent=configuration(1.12,.98,skew=skew)
        assert module.initial(parent)==pytest.approx(2.8)
        module.commit(module.checkpoint())
        module.begin_candidate()
        for height,phase in [(1.08,1.00),(1.02,1.01),(.98,1.02),(.92,1.04)]:
            state=configuration(height,phase,skew=skew)
            state.x[0]+=state.box[0]-state.box[2]
            state.x[2]+=state.box[2]*2
            assert module.evaluate(state)==pytest.approx(20*(height-phase))
        record=module.checkpoint()
        assert list(record)==["reference_A","target_A"]
        restored=SignedDistance(sys,cfg)
        restored.restore(record)
        restored.begin_candidate()
        assert restored.evaluate(configuration(.90,1.06,1.02,skew))==pytest.approx(-.16*20.4)
        dispersed=configuration(.45,.50,1.,skew)
        dispersed.x[[0,1,2],2]=[0,20/3,40/3]
        with pytest.raises(ValueError,match="Ambiguous periodic group center"):
            restored.evaluate(dispersed)


def test_fm_template_hides_advanced_options(input_system):
    from pacsq.config import template
    cfg=yaml.safe_load("\n".join(template("fm","openmm")))
    assert cfg["sampling"]["md_length_ps"]==10.
    assert cfg["engine"]["simulation"]["ensemble"]=="NVT"
    assert cfg["output"]["trajectory_interval_ps"]==.2
    assert "graph" not in cfg["selection"] and "mapping" not in cfg["selection"]


def test_fm_connectivity_mapping(input_system):
    pytest.importorskip("rdkit")
    from rdkit import Chem
    from pacsq.fm_prepare import _ligand_map
    s=MolecularSystem(input_system/"system.prmtop")
    # A permuted synthetic C–C–N chain. Coordinates need not match the SDF.
    a=Chem.MolFromSmiles("CCN")
    state=load_initial(input_system/"init.npz")
    heavy,count=_ligand_map(s,[2,0,1],a,state.x)
    assert heavy==(2,1,0) and count==1
    with pytest.raises(ValueError,match="one complete ligand residue"):
        _ligand_map(s,[1,2],Chem.MolFromSmiles("CC"),state.x)
