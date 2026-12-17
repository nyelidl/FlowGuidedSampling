# How FM-SMD steers the ligand

FM-SMD measures how far the ligand moves along the predicted atomic
directions relative to the protein. Between predictions, a moving harmonic
restraint favors motion along this coordinate. The [5TI7 protocol](../examples/5ti7/README.md)
updates the directions every 1 ps and advances the restraint every 2 fs.

## Projection in the protein frame

FM-SMD selects three groups of eight Cα atoms from the [atom map](ATOM_MAP.md).
It finds the two Cα atoms farthest apart and the third farthest from the
line through that pair. For each of these sites in turn, it selects the
eight closest Cα atoms still available. The three group centroids define
a coordinate frame that moves with the protein.

At each update, FM-Guidance evaluates the current structure at flow time
zero. FM-SMD saves the ligand heavy-atom positions and predicted vectors in
the protein frame. For $N$ heavy atoms, let $\mathbf{v}_i$ be the predicted
vector for atom $i$ and $\Delta\mathbf{r}_i$ its minimum-image displacement
since the update, expressed in the same frame. The steering coordinate is

$$
s = \frac{\sum_i \mathbf{v}_i \cdot \Delta\mathbf{r}_i}
{\sqrt{N}\,\sqrt{\sum_i \lVert\mathbf{v}_i\rVert^2}}.
$$

The normalization preserves the relative contributions of the atoms.
The pulling speed sets how fast the restraint center moves. If the
root-mean-square vector magnitude is at most 10⁻⁶ Å per unit of flow time,
FM-SMD turns off the restraint until the next update.

## Restraint and work

OpenMM applies a single harmonic restraint $U = k(s-c)^2/2$, where
$k$ is the spring constant and $c$ is the moving center. Differentiating
the projection gives forces on the ligand and reaction forces on the
protein atoms that define the frame.

The three work columns in `bias.csv` report cumulative values in kcal mol⁻¹.

| Column | What it measures |
| --- | --- |
| `pull_work_kcal_mol` | Change in bias energy as the center advances before each MD step, with coordinates held fixed |
| `update_work_kcal_mol` | Change in bias energy when the field and reference positions update and the center resets to zero |
| `total_work_kcal_mol` | Sum of pulling and update work |

The simulation continues through each update with the same coordinates,
velocities, integrator and thermostat random number stream.

## Configure the run

Start from [the example YAML](../configs/default.yaml) and set the
[input paths](../README.md#prepare-your-system). FM-SMD runs at fixed
volume and temperature (NVT) with particle mesh Ewald electrostatics,
a 1 nm cutoff, rigid water and constraints on bonds to hydrogen.

| YAML key | Setting |
| --- | --- |
| `simulation.timestep_fs` | Time step in fs |
| `simulation.temperature_K` | Temperature in K |
| `simulation.friction_ps_inverse` | Friction coefficient in ps⁻¹ |
| `simulation.duration_ns` | Run length in ns, covering a whole number of guidance intervals |
| `simulation.seed` | Positive integer below 2³¹ |
| `simulation.platform` | `CUDA`, `OpenCL`, `CPU` or `Reference` |
| `simulation.device_index` | Optional OpenMM device index for CUDA or OpenCL |
| `simulation.threads` | Optional CPU thread count |
| `simulation.plugin_directory` | Optional OpenMM plugin directory |
| `guidance.update_interval_ps` | Time between predictions in ps, a multiple of the MD time step |
| `guidance.device` | Model device, such as `cpu` or `cuda:0` |
| `guidance.flow_time` | Set to `0` for every prediction |
| `guidance.weights` | `ema` or `raw`. Omit to use the checkpoint default |
| `bias.spring_constant_kcal_mol_A2` | Spring constant in kcal mol⁻¹ Å⁻² |
| `bias.pulling_speed_A_ps` | Speed of the restraint center in Å/ps |
| `output.directory` | Directory for this run |
| `output.trajectory_interval_ps` | Time between frames in ps. Save a whole number of frames per guidance interval |
| `output.checkpoint_interval_ps` | Time between checkpoints in ps, a multiple of the guidance interval |
| `output.export_atomic_field` | Set to `true` to save vectors and projection parameters in `updates.json` |
| `output.force_audit` | Set to `true` to check the initial bias forces against finite differences |

Use positive values for time intervals, temperature and friction. The
spring constant and pulling speed can be zero. Both output flags default
to `false`. OpenMM uses nm, ps and kJ mol⁻¹ internally.
