# FM-SMD

FM-SMD is the steered MD component of [FlowGuidedSampling](../../README.md).
It steers a ligand in OpenMM without requiring a reference binding pose.
At each update, [FM-Guidance](../fm-guidance/) predicts a direction for each ligand heavy atom.
OpenMM projects the ligand's motion onto these directions and applies a moving
harmonic restraint along that projection.

**Try 5TI7** · [Install and run 1 ps](../../docs/5ti7.md) · [Run 20 ps or 5 ns](examples/5ti7/README.md) · [How the bias works](docs/METHOD.md)

## Prepare your system

Activate the [FlowGuidedSampling environment](../../docs/installation.md).
Copy [the example configuration](configs/default.yaml) to `smd.yaml` in your
run directory. Set the following paths relative to that file.

| YAML key | Input |
| --- | --- |
| `system.topology` | AMBER topology for the solvated system |
| `system.coordinates` | Equilibrated AMBER restart with positions, velocities and box vectors, or an NPZ with `positions_nm`, `velocities_nm_ps` and `box_nm` |
| `system.ligand_structure` | Ligand SDF in model atom order |
| `system.atom_map` | [JSON map](docs/ATOM_MAP.md) from model atoms to OpenMM particles |
| `guidance.checkpoint` | FM-Guidance model weights |
| `guidance.graph` and `guidance.graph_ligand` | [Cached molecular graph and matching RDKit molecule](../fm-guidance/docs/molecular_preparation.md) |

Use a fixed orthorhombic box longer than 2 nm along each axis. Keep the
protein whole and place the ligand in the intended periodic image.
Load checkpoints and graph files only from trusted sources.

## Run a simulation

Set `output.directory` to a new directory for each run. The example uses
CUDA for both the model and OpenMM. To run on a CPU, set `guidance.device`
to `cpu` and `simulation.platform` to `CPU`. You can also run inference on
the CPU while keeping OpenMM on CUDA.

Start the simulation from the run directory.

```sh
fm-smd run --config smd.yaml
```

To launch the same run from Python, use the following call instead.

```python
from fm_smd import run

status = run("smd.yaml")
```

## Inspect the results

- `status.json` gives the latest saved step, simulation time and checkpoint path.
- `initial.pdb` and `final.pdb` show the solute at the start and at the latest checkpoint.
- `resolved_config.json` records the settings, software versions, input checksums and solute atom order.

Each `chunk_*` directory holds one segment of the run. Open `trajectory.dcd`
with `initial.pdb` to view the solute. Use `bias.csv` to plot the projection,
restraint target and work over time. See `updates.json` for each field update.
To save the individual atomic vectors, set `output.export_atomic_field` to `true`.

The moving restraint changes the dynamics. Account for the bias before
estimating equilibrium populations or binding rates.

## Resume a run

Keep the full `chunk_*` directory, including `checkpoint.chk`, `restart.npz`
and `commit.json`. Use the original configuration, input files, software
versions and OpenMM platform. Pass the latest checkpoint path from
`status.json` to `fm-smd resume`. The [5TI7 example](examples/5ti7/README.md)
shows how to pause at 10 ps and continue to 20 ps.

[Cite FlowGuidedSampling](https://doi.org/10.26434/chemrxiv.15014108/v1) · [FM-SMD references](CITATION.cff) · [MIT license](LICENSE) · [Third-party notices](THIRD_PARTY_NOTICES.md)
