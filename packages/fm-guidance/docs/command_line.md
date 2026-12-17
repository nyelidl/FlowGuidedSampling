# Command line

Run `fm-guidance --help` to list commands or `fm-guidance --version` to check your installation. Edit the [YAML templates](configuration.md) for your data and run the commands from `packages/fm-guidance`.

| Command | Result |
| --- | --- |
| `fm-guidance prepare --config configs/prepare.yaml` | Receptor and ligand graphs, exit paths and training poses |
| `fm-guidance train --config configs/train.yaml` | Model checkpoints and training logs |
| `fm-guidance train --config configs/train.yaml --resume` | Training continues from the latest checkpoint |
| `fm-guidance finetune --config configs/finetune.yaml` | Target-specific checkpoints and `held_out_guidance.csv` |
| `fm-guidance predict --config configs/predict.yaml` | Atomic vectors for one frame in an NPZ file |
| `fm-guidance integrate --config configs/predict.yaml` | Ligand coordinates over virtual flow time in an NPZ file |
| `fm-guidance evaluate --config configs/evaluate.yaml` | Changes in ligand pose after one virtual step, in CSV format |

Choose different `output` paths for `predict` and `integrate` to keep both results.

## Read the evaluation

For each [held-out pose](reproducibility.md#ta-m2), `evaluate` keeps the receptor fixed and compares two updates. `step_0.05` advances flow time by 0.05. `matched_0.1A` targets an RMS displacement of 0.1 Å across ligand heavy atoms.

A positive `improvement_A` means the ligand moved closer to the reference pose. `atomic_velocity_cosine` compares the predicted direction with the direction toward the reference pose after projecting that displacement onto the ligand’s allowed motions. `atomic_RMS_displacement_A` gives the actual size of the move.
