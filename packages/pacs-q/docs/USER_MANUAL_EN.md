# PaCS-Q 2.0.0 · User manual

[English](USER_MANUAL_EN.md) | [日本語](USER_MANUAL_JA.md) | [简体中文](USER_MANUAL_ZH.md) | [ภาษาไทย](USER_MANUAL_TH.md)

## 1. How PaCS-Q selects a trajectory

Each cycle starts several short MD trajectories from the same structure. PaCS-Q scores the saved frames and uses the selected frame to start the next cycle. Choose a selection rule that matches the motion you want to follow, such as a decrease in the distance between a ligand and its binding pocket.

| Task | Command |
|---|---|
| Run classical MD with OpenMM or AMBER | `pacs_q_md` |
| Run AMBER QM/MM with `sander` or `sander.MPI` | `pacs_q` |
| Run FM-PaCS-MD with OpenMM | `pacs_q_fm` |
| Prepare inputs, check progress or merge trajectories | `pacs_q_tool` |

To apply a steering force during MD, use [FM-SMD](../../fm-smd/README.md).

## 2. Installation

The [FlowGuidedSampling installer](../../../docs/installation.md) sets up PaCS-Q, FM-Guidance and FM-SMD together with OpenMM. If the environment is already active, go to section 3.

To install PaCS-Q separately, use Python 3.10 or later on a POSIX system with file locking. Run the commands below from `packages/pacs-q` and choose one installation option. AMBER and MPI use executables from your `PATH`. To run FM-PaCS-MD, use Python 3.11 or later and the [PyTorch and PyG dependencies for FM-Guidance](../../fm-guidance/docs/installation.md).

### Create a virtual environment

```bash
python -m venv .venv
source .venv/bin/activate
```

### OpenMM

```bash
python -m pip install '.[openmm]'
pacs_q_md --version
```

### AMBER / QM/MM

```bash
python -m pip install .
pacs_q --version
```

### OpenMM + FM-Guidance

```bash
python -m pip install '../fm-guidance[train]' '.[fm]'
pacs_q_fm --version
```

## 3. Run a distance-guided example

Run the six-atom OpenMM example from `packages/pacs-q`. It takes two cycles, with two trajectories per cycle. PaCS-Q selects the frame with the shortest distance between the two atom groups.

Open `examples/results_distance/progress.dat` to see the initial distance and the value selected in each cycle. After merging, load `analysis/merged_topology.pdb` and `analysis/merged.dcd` together from the results directory.

```bash
pacs_q_tool check examples/distance.yaml
pacs_q_md --config examples/distance.yaml
pacs_q_tool status --run-dir examples/results_distance
pacs_q_tool merge --run-dir examples/results_distance
```

## 4. Configure your system in YAML

Use `pacs_q_tool list` to see the selection methods and `info` to inspect their parameters. Generate a template with `init`, replace the `REQUIRED` entries, then run `check`. Paths are relative to the YAML file.

- Set `engine.type` and `selection.type` to choose the MD engine and selection rule. Use each key only once.
- Set `md_length_ps` to the length of **one** trajectory. Each cycle runs `candidates` trajectories. Choose output intervals that are whole multiples of the integration step. The trajectory interval must divide the trajectory length evenly.
- Specify atom groups with an MDAnalysis expression, an AMBER mask starting with `:`, `@` or `!`, or an ordered list of zero-based atom indices.
- With `--config`, you can override cycles (`-cy`), trajectories per cycle (`-cd`), topology (`-p`), starting coordinates (`-c`) and the output directory (`-d`).

In the tables, `*` marks a required value and `null` leaves the option unset. Templates may supply their own values. For example, the FM template uses 10 ps trajectories, a 0.2 ps output interval and NVT dynamics with a friction coefficient of 2 ps⁻¹.

```bash
pacs_q_tool list
pacs_q_tool info distance
pacs_q_tool init distance --engine openmm -o distance.yaml
```

Replace the placeholders in `distance.yaml` before checking the file.

```bash
pacs_q_tool check distance.yaml
```

### `system`

| Key | Type | Default | Unit | Range or choices |
|---|---|---|---|---|
| `topology` | `str` | `*` | — | — |
| `coordinates` | `str` | `*` | — | — |

### `sampling`

| Key | Type | Default | Unit | Range or choices |
|---|---|---|---|---|
| `cycles` | `int` | `100` | — | ≥ 1 |
| `candidates` | `int` | `5` | — | ≥ 1 |
| `md_length_ps` | `int / float` | `100.0` | ps | ≥ 1e-05 |
| `seed_protocol` | `str` | `"pacsq_v2"` | — | pacsq_v2, manuscript |
| `system_id` | `str` | `null` | — | — |
| `replica` | `int` | `null` | — | ≥ 1 |

### `output`

| Key | Type | Default | Unit | Range or choices |
|---|---|---|---|---|
| `directory` | `str` | `"results"` | — | — |
| `trajectory_interval_ps` | `int / float` | `2.0` | ps | ≥ 1e-05 |
| `energy_interval_ps` | `int / float` | `null` | ps | ≥ 1e-05 |
| `checkpoint_interval_ps` | `int / float` | `null` | ps | ≥ 1e-05 |
| `strip_water` | `bool` | `false` | — | — |
| `strip_ions` | `bool` | `false` | — | — |
| `removable_ions` | `list` | `[]` | — | — |

## 5. Choose a selection method

Choose one collective variable (CV) per run. Set `objective` to `minimize` for the smallest value, `maximize` for the largest or `target` for the value closest to `target`. For a periodic CV, specify `period` in the same units as the target. FM always selects the largest projection.

Use the examples below as starting points. Files under `demo_inputs/` are included. For examples that use `inputs/`, supply your own system and adjust the atom selections.

### Distance · `distance`

Track the distance in Å between the centers of `group1` and `group2`. Use `center1` and `center2` to choose a center of mass or a geometric center for each group. For binding, minimize the distance. For separation, maximize it. With periodic boundaries, PaCS-Q reconstructs each molecule and measures the nearest-image distance.

| Key | Type | Default | Unit | Range or choices |
|---|---|---|---|---|
| `group1` | `str / list` | `*` | — | — |
| `group2` | `str / list` | `*` | — | — |
| `center1` | `str` | `"mass"` | — | mass, geometry |
| `center2` | `str` | `"mass"` | — | mass, geometry |
| `periodic` | `bool` | `true` | — | — |

[`examples/distance.yaml`](../examples/distance.yaml)

```yaml
system:
  topology: demo_inputs/system.prmtop
  coordinates: demo_inputs/init.npz
sampling:
  cycles: 2
  candidates: 2
  md_length_ps: 0.008
engine:
  type: openmm
  simulation:
    ensemble: NVT
    nonbonded_method: CutoffPeriodic
  platform:
    name: Reference
selection:
  type: distance
  group1:
  - 3
  - 4
  - 5
  group2:
  - 0
  - 1
  - 2
output:
  directory: results_distance
  trajectory_interval_ps: 0.002
  strip_water: false
```

### RMSD · `rmsd`

Measure the RMSD of `group` from `reference` in Å. By default, the same atoms define the fit and the RMSD. To measure ligand RMSD after fitting the protein, select the ligand in `group` and the protein atoms in `alignment` and `reference_alignment`. Set `reference_group` if the reference uses a different selection.

Match atom names and order, including symmetry-equivalent atoms. Use `fit: false` only for coordinates already in the same reference frame.

| Key | Type | Default | Unit | Range or choices |
|---|---|---|---|---|
| `group` | `str / list` | `*` | — | — |
| `reference` | `str` | `*` | — | — |
| `reference_group` | `str / list` | `null` | — | — |
| `alignment` | `str / list` | `null` | — | — |
| `reference_alignment` | `str / list` | `null` | — | — |
| `periodic` | `bool` | `true` | — | — |
| `fit` | `bool` | `true` | — | — |

[`examples/rmsd.yaml`](../examples/rmsd.yaml)

```yaml
system:
  topology: demo_inputs/system.prmtop
  coordinates: demo_inputs/init.npz
sampling:
  cycles: 2
  candidates: 2
  md_length_ps: 0.008
engine:
  type: openmm
  simulation:
    ensemble: NVT
    nonbonded_method: CutoffPeriodic
  platform:
    name: Reference
selection:
  type: rmsd
  group:
  - 0
  - 1
  - 2
  reference: demo_inputs/ref.pdb
output:
  directory: results_rmsd
  trajectory_interval_ps: 0.002
  strip_water: false
```

```bash
pacs_q_tool check examples/rmsd.yaml
pacs_q_md --config examples/rmsd.yaml
```

### Contacts · `contact`

Count unique pairs within `cutoff_A` between two groups. Use `pairs: atom` to count atom pairs or `pairs: residue` to count each residue pair once as soon as any two of its atoms are within the cutoff. An atom or residue cannot form a contact with itself.

| Key | Type | Default | Unit | Range or choices |
|---|---|---|---|---|
| `group1` | `str / list` | `*` | — | — |
| `group2` | `str / list` | `*` | — | — |
| `cutoff_A` | `int / float` | `4.5` | A | ≥ 0.001 |
| `pairs` | `str` | `"atom"` | — | atom, residue |
| `periodic` | `bool` | `true` | — | — |

[`examples/contact.yaml`](../examples/contact.yaml)

```yaml
system:
  topology: demo_inputs/system.prmtop
  coordinates: demo_inputs/init.npz
sampling:
  cycles: 2
  candidates: 2
  md_length_ps: 0.008
engine:
  type: openmm
  simulation:
    ensemble: NVT
    nonbonded_method: CutoffPeriodic
  platform:
    name: Reference
selection:
  type: contact
  group1:
  - 0
  - 1
  - 2
  group2:
  - 3
  - 4
  - 5
  objective: maximize
output:
  directory: results_contact
  trajectory_interval_ps: 0.002
  strip_water: false
```

```bash
pacs_q_tool check examples/contact.yaml
pacs_q_md --config examples/contact.yaml
```

### Radius of gyration · `rg`

Use the radius of gyration (Å) to follow compaction or expansion of `group`. Choose `center: mass` for mass weighting or `center: geometry` to weight all atoms equally. Under periodic boundaries, choose a group that fits within one unambiguous periodic image.

| Key | Type | Default | Unit | Range or choices |
|---|---|---|---|---|
| `group` | `str / list` | `*` | — | — |
| `center` | `str` | `"mass"` | — | mass, geometry |
| `periodic` | `bool` | `true` | — | — |

[`examples/rg.yaml`](../examples/rg.yaml)

```yaml
system:
  topology: demo_inputs/system.prmtop
  coordinates: demo_inputs/init.npz
sampling:
  cycles: 2
  candidates: 2
  md_length_ps: 0.008
engine:
  type: openmm
  simulation:
    ensemble: NVT
    nonbonded_method: CutoffPeriodic
  platform:
    name: Reference
selection:
  type: rg
  group:
  - 0
  - 1
  - 2
output:
  directory: results_rg
  trajectory_interval_ps: 0.002
  strip_water: false
```

```bash
pacs_q_tool check examples/rg.yaml
pacs_q_md --config examples/rg.yaml
```

### Solvent-accessible surface area · `sasa`

Track solvent exposure in Å² with the Shrake–Rupley method. The default probe radius is 1.4 Å, with 240 points per atom. By default, all non-water atoms and all target atoms can occlude the surface. Set `occluders: all` to include water. PaCS-Q calculates the area before removing solvent from the saved trajectory.

| Key | Type | Default | Unit | Range or choices |
|---|---|---|---|---|
| `group` | `str / list` | `*` | — | — |
| `occluders` | `str / list` | `null` | — | — |
| `probe_radius_A` | `int / float` | `1.4` | A | ≥ 0.001 |
| `sphere_points` | `int` | `240` | — | ≥ 12 |
| `periodic` | `bool` | `true` | — | — |

[`examples/sasa.yaml`](../examples/sasa.yaml)

```yaml
system:
  topology: demo_inputs/system.prmtop
  coordinates: demo_inputs/init.npz
sampling:
  cycles: 2
  candidates: 2
  md_length_ps: 0.008
engine:
  type: openmm
  simulation:
    ensemble: NVT
    nonbonded_method: CutoffPeriodic
  platform:
    name: Reference
selection:
  type: sasa
  group:
  - 0
  - 1
  - 2
output:
  directory: results_sasa
  trajectory_interval_ps: 0.002
  strip_water: false
```

```bash
pacs_q_tool check examples/sasa.yaml
pacs_q_md --config examples/sasa.yaml
```

**Atomic radii (Å)** · H 1.20, C 1.70, N 1.55, O 1.52, F 1.47, Na 2.27, Mg 1.73, P 1.80, S 1.80, Cl 1.75, K 2.75, Ca 2.31, Mn 1.97, Fe 1.94, Co 1.92, Ni 1.63, Cu 1.40, Zn 1.39, Se 1.90, Br 1.85, I 1.98

### Signed distance · `signed_distance`

Project the displacement from a reference to the center of `group` onto the normalized `axis`. Choose a reference group (`reference`) or a fixed point (`reference_point_A`). The result is in Å and changes sign as the group crosses the reference plane.

For a membrane, choose an axis normal to the plane, preferably along a reciprocal lattice vector. The axis stays fixed as the membrane tilts. PaCS-Q tracks the periodic images of the target and reference separately across cycles and restarts.

| Key | Type | Default | Unit | Range or choices |
|---|---|---|---|---|
| `group` | `str / list` | `*` | — | — |
| `reference` | `str / list` | `null` | — | — |
| `reference_point_A` | `list` | `null` | A | — |
| `axis` | `list` | `[0.0, 0.0, 1.0]` | — | — |
| `center` | `str` | `"mass"` | — | mass, geometry |
| `periodic` | `bool` | `true` | — | — |

[`examples/signed_distance.yaml`](../examples/signed_distance.yaml)

```yaml
system:
  topology: demo_inputs/system.prmtop
  coordinates: demo_inputs/init.npz
sampling:
  cycles: 2
  candidates: 2
  md_length_ps: 0.008
engine:
  type: openmm
  simulation:
    ensemble: NVT
    nonbonded_method: CutoffPeriodic
  platform:
    name: Reference
selection:
  type: signed_distance
  group:
  - 3
  - 4
  - 5
  reference:
  - 0
  - 1
  - 2
  axis:
  - 0
  - 0
  - 1
output:
  directory: results_signed_distance
  trajectory_interval_ps: 0.002
  strip_water: false
```

```bash
pacs_q_tool check examples/signed_distance.yaml
pacs_q_md --config examples/signed_distance.yaml
```

For a membrane crossing, point `examples/membrane.yaml` to a solvated membrane system. Select atoms at similar heights along the membrane normal to define the reference plane. Use a short enough frame interval to follow the crossing.

[`examples/membrane.yaml`](../examples/membrane.yaml)

```yaml
system: {topology: inputs/membrane.prmtop, coordinates: inputs/membrane.rst7}
sampling: {cycles: 20, candidates: 5, md_length_ps: 10.0}
engine:
  type: openmm
  simulation: {ensemble: NVT, timestep_fs: 2.0, temperature_K: 300.0, friction_ps_inverse: 2.0}
  platform: {name: CUDA, precision: mixed}
selection:
  type: signed_distance
  objective: minimize
  group: ":LIG"
  reference: ":POPC@P"
  axis: [0.0, 0.0, 1.0]
  periodic: true
output: {directory: results_membrane, trajectory_interval_ps: 0.2}
```

```bash
pacs_q_tool check examples/membrane.yaml
pacs_q_md --config examples/membrane.yaml
```

### FM projection · `fm`

For `N` ligand heavy atoms, the score is `S = dot(V, D) / (sqrt(N) * norm(V))` in Å. `V` is the predicted field and `D` is the ligand displacement after aligning the protein to the starting frame of this cycle. Only the protein atoms define the alignment. PaCS-Q selects the highest score even when all scores are negative. Each cycle has its own field, so compare poses across cycles with a separate observable.

| Key | Type | Default | Unit | Range or choices |
|---|---|---|---|---|
| `checkpoint` | `str` | `*` | — | — |
| `ligand` | `str` | `*` | — | — |
| `protein_selection` | `str / list` | `"protein"` | — | — |
| `ligand_selection` | `str / list` | `"resname LIG"` | — | — |
| `mapping` | `str` | `null` | — | — |
| `protein` | `str` | `null` | — | — |
| `embeddings` | `str` | `null` | — | — |
| `esm_weights` | `str` | `null` | — | — |
| `esm_cache` | `str` | `null` | — | — |
| `graph` | `str` | `null` | — | — |
| `graph_ligand` | `str` | `null` | — | — |
| `device` | `str` | `"cpu"` | — | — |
| `weights` | `str` | `null` | — | ema, raw |

See section 7 for pretrained and fine-tuned configurations.

## 6. Set up the MD engine

**OpenMM.** Use Verlet for NVE and Langevin or LangevinMiddle for NVT or NPT. For NPT, choose a periodic nonbonded method. The Monte Carlo barostat defaults to 1 bar and attempts a volume change every 25 steps. For PME, check the box dimensions and cutoff.

Select `CUDA` or `OpenCL` for GPU runs and `CPU` or `Reference` for CPU runs. Quote the device index, for example `device_index: "0"`. Set the initial and candidate velocity policies separately to reuse velocities or draw new ones at the chosen temperature. Energy logs and temporary checkpoints can have their own output intervals.

**AMBER and QM/MM.** Set `md_input` to the AMBER input file. Match `md_length_ps` to `nstlim × dt` and `trajectory_interval_ps` to `ntwx × dt`. The examples below use `pmemd.cuda` for classical MD and `sander` for QM/MM.

### `engine.type: openmm`

| Key | Type | Default | Unit | Range or choices |
|---|---|---|---|---|
| `random_seed` | `int` | `20261201` | — | ≥ 1 |

#### `engine.simulation`

| Key | Type | Default | Unit | Range or choices |
|---|---|---|---|---|
| `ensemble` | `str` | `"NPT"` | — | NVE, NVT, NPT |
| `timestep_fs` | `int / float` | `2.0` | fs | ≥ 0.001 |
| `temperature_K` | `int / float` | `300.0` | K | ≥ 0.01 |
| `friction_ps_inverse` | `int / float` | `1.0` | ps^-1 | ≥ 1e-05 |
| `integrator` | `str` | `"langevin_middle"` | — | langevin_middle, langevin, verlet |
| `constraints` | `str` | `"HBonds"` | — | none, HBonds, AllBonds, HAngles |
| `context_box` | `str` | `"topology"` | — | topology, state |
| `rigid_water` | `bool` | `true` | — | — |
| `constraint_tolerance` | `int / float` | `1e-05` | — | ≥ 1e-10 |
| `nonbonded_method` | `str` | `"PME"` | — | PME, Ewald, LJPME, CutoffPeriodic, CutoffNonPeriodic, NoCutoff |
| `nonbonded_cutoff_nm` | `int / float` | `1.0` | nm | ≥ 0.001 |
| `ewald_error_tolerance` | `int / float` | `0.0005` | — | ≥ 1e-10 |
| `pressure_bar` | `int / float` | `null` | bar | ≥ 0.01 |
| `barostat_interval_steps` | `int` | `null` | steps | ≥ 1 |
| `hydrogen_mass_amu` | `int / float` | `null` | amu | ≥ 1.0 |
| `initial_velocities` | `str` | `"input"` | — | input, thermal |
| `candidate_velocities` | `str` | `"thermal"` | — | input, thermal |
| `minimize_first_cycle` | `bool` | `false` | — | — |

#### `engine.platform`

| Key | Type | Default | Unit | Range or choices |
|---|---|---|---|---|
| `name` | `str` | `"auto"` | — | — |
| `device_index` | `str` | `null` | — | — |
| `precision` | `str` | `null` | — | single, mixed, double |
| `deterministic_forces` | `bool` | `null` | — | — |
| `cpu_threads` | `int` | `null` | — | ≥ 1 |

[`examples/nve.yaml`](../examples/nve.yaml)

```yaml
system:
  topology: demo_inputs/system.prmtop
  coordinates: demo_inputs/init.npz
sampling:
  cycles: 2
  candidates: 2
  md_length_ps: 0.008
engine:
  type: openmm
  simulation:
    ensemble: NVE
    nonbonded_method: CutoffPeriodic
    integrator: verlet
  platform:
    name: Reference
selection:
  type: distance
  group1:
  - 3
  - 4
  - 5
  group2:
  - 0
  - 1
  - 2
output:
  directory: results_nve
  trajectory_interval_ps: 0.002
  strip_water: false
```

```bash
pacs_q_tool check examples/nve.yaml
pacs_q_md --config examples/nve.yaml
```

[`examples/npt.yaml`](../examples/npt.yaml)

```yaml
system:
  topology: demo_inputs/system.prmtop
  coordinates: demo_inputs/init.npz
sampling:
  cycles: 2
  candidates: 2
  md_length_ps: 0.008
engine:
  type: openmm
  simulation:
    ensemble: NPT
    nonbonded_method: CutoffPeriodic
    integrator: langevin_middle
  platform:
    name: Reference
selection:
  type: distance
  group1:
  - 3
  - 4
  - 5
  group2:
  - 0
  - 1
  - 2
output:
  directory: results_npt
  trajectory_interval_ps: 0.002
  strip_water: false
```

```bash
pacs_q_tool check examples/npt.yaml
pacs_q_md --config examples/npt.yaml
```

### `engine.type: amber`

| Key | Type | Default | Unit | Range or choices |
|---|---|---|---|---|
| `executable` | `str` | `"pmemd.cuda"` | — | — |
| `md_input` | `str` | `*` | — | — |
| `launcher` | `list` | `[]` | — | — |
| `options` | `list` | `[]` | — | — |
| `random_seed` | `int` | `20261201` | — | ≥ 1 |
| `auxiliary_inputs` | `list` | `[]` | — | — |

[`examples/amber.yaml`](../examples/amber.yaml)

```yaml
system: {topology: demo_inputs/system.prmtop, coordinates: demo_inputs/init.npz}
sampling: {cycles: 2, candidates: 1, md_length_ps: 0.004}
engine: {type: amber, executable: pmemd.cuda, md_input: tutorial_mm.in}
selection: {type: distance, group1: [0], group2: [3]}
output: {directory: results_amber, trajectory_interval_ps: 0.002}
```

```bash
pacs_q_tool check examples/amber.yaml
pacs_q_md --config examples/amber.yaml
```

### `engine.type: qmmm`

| Key | Type | Default | Unit | Range or choices |
|---|---|---|---|---|
| `executable` | `str` | `"sander.MPI"` | — | — |
| `md_input` | `str` | `*` | — | — |
| `launcher` | `list` | `["mpirun", "-np", "24"]` | — | — |
| `options` | `list` | `[]` | — | — |
| `random_seed` | `int` | `20261201` | — | ≥ 1 |
| `auxiliary_inputs` | `list` | `[]` | — | — |
| `orca_template` | `str` | `null` | — | — |

[`examples/qmmm.yaml`](../examples/qmmm.yaml)

```yaml
system: {topology: demo_inputs/system.prmtop, coordinates: demo_inputs/init_nonperiodic.npz}
sampling: {cycles: 2, candidates: 1, md_length_ps: 0.004}
engine: {type: qmmm, executable: sander, launcher: [], md_input: tutorial_qmmm.in}
selection: {type: rmsd, group: [0, 1, 2], reference: demo_inputs/ref.pdb}
output: {directory: results_qmmm, trajectory_interval_ps: 0.002}
```

```bash
pacs_q_tool check examples/qmmm.yaml
pacs_q --config examples/qmmm.yaml
```

## 7. Run FM-PaCS-MD with PaCS-Q

FM-PaCS-MD uses flow matching (FM) to select a frame from each cycle of parallel cascade selection MD.

At the start of each cycle, FM-Guidance predicts a direction for each ligand heavy atom at flow time `t = 0`. OpenMM then runs short trajectories without an FM bias. PaCS-Q aligns each frame to the starting protein, projects the ligand displacement onto the predicted field and selects the largest projection. This step requires neither a pocket center nor a reference ligand pose.

For a complete example with a pretrained model and prepared inputs, follow the [5TI7 walkthrough](../../../docs/5ti7.md).

### Create an FM configuration

```bash
pacs_q_tool init fm --engine openmm -o fm.yaml
```

**ESM-2 embeddings** for the pretrained and fine-tuned models can share a cache.

- Set `PACSQ_ESM_CACHE` to reuse sequence embeddings. The default is `$XDG_CACHE_HOME/pacsq/esm2_t33_650M_UR50D` or `~/.cache/pacsq/esm2_t33_650M_UR50D`. Cache filenames are the SHA-256 hash of each chain sequence followed by `.pt`.
- For new sequences, set `PACSQ_ESM_WEIGHTS` to a local ESM-2 650M weight file. YAML settings `esm_cache` and `esm_weights` take precedence.
- To use precomputed embeddings directly, supply `embeddings` with one tensor per chain in receptor order, each with shape `(residues, 1280)`.

### Use a pretrained model

1. Prepare an AMBER topology, a matching starting state, a single-ligand SDF with the correct connectivity and stereochemistry, and a pretrained checkpoint. The model uses the current MD coordinates, so the SDF conformer need not match the starting pose.
2. Select complete protein chains with `protein_selection` and one complete, noncovalently bound ligand residue with `ligand_selection`. Check that each protein residue has one N, CA and C backbone atom.
3. Inspect `fm_cache/…/atom_map.json` after preparation. If connectivity and stereochemistry leave several chemically distinct matches, specify `mapping` explicitly.

To reuse a prepared graph, supply the matching `graph`, `graph_ligand` and `mapping` files. Load model and graph files only from trusted sources.

Set the input paths, atom selections and device in `fm.yaml`. Prepare the system and start sampling with the following commands.

[`examples/fm.yaml`](../examples/fm.yaml)

```yaml
system:
  topology: inputs/system.prmtop
  coordinates: inputs/system.rst7
sampling: {cycles: 100, candidates: 5, md_length_ps: 10.0}
engine:
  type: openmm
  simulation: {ensemble: NVT, timestep_fs: 2.0, temperature_K: 300.0, friction_ps_inverse: 2.0}
  platform: {name: CUDA, device_index: "0", precision: mixed, deterministic_forces: true}
selection:
  type: fm
  checkpoint: inputs/pretrained.pt
  protein_selection: protein
  ligand_selection: resname LIG
  ligand: inputs/ligand.sdf
  weights: ema
  device: cuda
output: {directory: results_fm, trajectory_interval_ps: 0.2, strip_water: true, strip_ions: false}
```

```bash
pacs_q_tool prepare fm --config fm.yaml
pacs_q_fm --config fm.yaml
```

### Use a fine-tuned model

After [fine-tuning in FM-Guidance](../../fm-guidance/docs/finetuning.md), point `checkpoint` to the new model and choose a new `output.directory`. Use `weights: raw` for TA-M2 and `weights: ema` for the pretrained epoch-400 model.

[`examples/fm_finetuned.yaml`](../examples/fm_finetuned.yaml)

```yaml
system:
  topology: inputs/system.prmtop
  coordinates: inputs/system.rst7
sampling: {cycles: 100, candidates: 5, md_length_ps: 10.0}
engine:
  type: openmm
  simulation: {ensemble: NVT, timestep_fs: 2.0, temperature_K: 300.0, friction_ps_inverse: 2.0}
  platform: {name: CUDA, device_index: "0", precision: mixed, deterministic_forces: true}
selection:
  type: fm
  checkpoint: inputs/finetuned.pt
  protein_selection: protein
  ligand_selection: resname LIG
  ligand: inputs/ligand.sdf
  weights: raw
  device: cuda
output: {directory: results_ft, trajectory_interval_ps: 0.2, strip_water: true, strip_ions: false}
```

```bash
pacs_q_tool check examples/fm_finetuned.yaml
pacs_q_fm --config examples/fm_finetuned.yaml
```

### Track distance and RMSD

Add `observables` to your YAML to record extra measurements in `progress.dat` without changing which frame is selected. For this example, adjust the pocket residue numbers, atom names and reference atom order to match your system.

```yaml
observables:
  pocket_distance:
    type: distance
    group1: "resname LIG"
    group2: "resid 25 26"
  reference_rmsd:
    type: rmsd
    group: "resname LIG and not name H*"
    reference: reference.pdb
    alignment: "protein and name CA"
    reference_alignment: "protein and name CA"
```

## 8. Read the output and resume a run

Read `progress.dat` for the selected value at each cycle. Cycle 0 is the starting structure. Its FM score is `nan` because there is no previous structure to measure displacement from. To track a quantity across cycles, record a distance or RMSD under `observables`.

`Aggregate_MD_ps` counts all candidate trajectories. For example, five 10 ps trajectories add 50 ps per cycle. To see how much of each trajectory contributed to the selected path, use `selected_path_ps` in `analysis/frame_metadata.csv` after merging.

Resume with the same inputs and configuration. PaCS-Q restores the last completed cycle from `selected_restart.npz` and repeats any interrupted cycle. To extend the run, increase `sampling.cycles` to the desired **total**.

```text
results/
  initial/state.npz
  initial/stored.pdb
  resolved_config.yaml
  run_metadata.json
  progress.dat
  cycles/000001/candidate_scores.csv
  cycles/000001/cycle.json
  cycles/000001/selected_segment.npz
  cycles/000001/selected_restart.npz
  fm_cache/
  analysis/
```

**Distance example**

```bash
pacs_q_md --config examples/distance.yaml --resume
```

**FM example**

```bash
pacs_q_fm --config fm.yaml --resume
```

## 9. Merge and view the selected path

Run these commands from the results directory or pass its path with `--run-dir`. The merged trajectory starts at the initial structure and follows each selected branch up to the frame that started the next cycle. PaCS-Q keeps molecules whole across periodic boundaries. Save frames frequently enough to follow each crossing.

Open `analysis/merged.dcd` with `analysis/merged_topology.pdb`. To trace a frame back to its cycle and candidate, look it up in `analysis/frame_metadata.csv`.

```bash
pacs_q_tool status
pacs_q_tool merge
pacs_q_tool vmd
```

From the run directory, load the generated script in the VMD Tk Console.

```tcl
source v.vmd
```

To free disk space, preview the temporary files below. Run `pacs_q_tool clean` to remove the listed files.

```bash
pacs_q_tool clean --dry-run
```

## 10. Remove water or ions from a trajectory

To keep a full trajectory for later analysis, leave `strip_water` and `strip_ions` at `false` and remove solvent when merging. To save disk space during the simulation, enable these options under `output`. Atoms omitted when saving cannot be recovered from the trajectory.

`strip_water` removes recognized water residues. For ions, list the residue names under `removable_ions` or pass `--removable-ion` when merging. Include only the bulk ions you want to remove. Scoring and restart files always use the full system.

```bash
pacs_q_md --config examples/stripped.yaml
pacs_q_tool merge --run-dir examples/results_stripped --strip-water --strip-ions --removable-ion 'Na+'
pacs_q_tool vmd --run-dir examples/results_stripped
```

## 11. Troubleshooting

| Problem | What to try |
|---|---|
| `Required optional dependency not installed` | Activate the environment used for installation. Install the corresponding option in section 2. |
| Unknown YAML key or engine | Compare your file with a fresh `pacs_q_tool init` template. |
| CUDA fails to start or runs out of memory | Check the driver, device index and free memory. To run on the CPU, set `engine.platform.name` to `CPU` and, for FM, `selection.device` to `cpu`. |
| Missing ESM embeddings | Check the sequence cache or set `PACSQ_ESM_WEIGHTS` to the local ESM-2 model. |
| Ambiguous checkpoint | Specify `weights: ema` or `weights: raw` for that model. |
| Atom mapping fails | Check the SDF and select one complete ligand residue. Ensure each selected protein residue has N, CA and C atoms. Use an explicit atom map if the match is ambiguous. |
| Ambiguous periodic center | Choose a compact group or a single reference plane and check the box vectors. |
| DCD atom count mismatch | Load the PDB created in the same merge. |
| Input or version mismatch on restart | Restore the original files and software version. For changed inputs, choose a new output directory. |

## 12. Use existing 1.x inputs

Use the original version to finish an existing 1.x run. To merge an older run, keep the full `sum-all.sh` history and supply the starting restart file with `--initial`.

For a new run with legacy flags, use `-md` for AMBER input, `-qm` for QM/MM input and `-r` for an RMSD reference. With distance selection, `-m b` favors binding and `-m u` favors separation. The OpenMM `-cf` file accepts `temperature`, `pressure`, `timestep`, `friction`, `steps` and `traj_interval`.

In 2.0, `--resume -cy 150` sets the total to 150 cycles. Use `--rerun -cy 50` to add 50 cycles to a compatible run.

**1.x**

```bash
pacs_q_tool merge --run-dir old/MDrun --initial old/start.rst7
```

**OpenMM**

```bash
pacs_q_md -cy 100 -cd 5 -e OpenMM -cf legacy.json -p system.prmtop -c system.rst7 -s 'resname LIG' -s2 'resid 25' -m b
```

**YAML**

```bash
pacs_q_md --config distance.yaml --resume -cy 150
```

## 13. How to cite the software

Cite [FlowGuidedSampling](../../../CITATION.cff) for the software and the two papers below for PaCS-Q. For FM-PaCS-MD, also cite the [sampling study](../../../README.md#citation).

- [PaCS-Q · J. Chem. Theory Comput.](https://doi.org/10.1021/acs.jctc.5c00169)
- [PaCS-Q · J. Chem. Inf. Model.](https://doi.org/10.1021/acs.jcim.5c00936)

[PaCS-Q references](../CITATION.cff) · [Third-party notices](../THIRD_PARTY_NOTICES.md)
