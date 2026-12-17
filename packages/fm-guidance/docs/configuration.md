# Configuration

Choose a YAML template and set its paths relative to the directory where you run `fm-guidance`, or use absolute paths. Inside CSV files, `source_dir` and `bank` are relative to the CSV file itself.

| Template | Inputs | Settings |
| --- | --- | --- |
| [prepare](../configs/prepare.yaml) | `manifest`, `work_dir` and `esm_cache` or `esm_weights` | `blocks`, `verified_paths`, `device` |
| [train](../configs/train.yaml) | `seed`, `training` and `paths` for the manifest, graphs, poses and output | `paths.device`, `paths.validation_manifest` |
| [finetune](../configs/finetune.yaml) | `manifest`, `system`, `graphs`, `paths`, `checkpoint`, `evaluation_bank` and `output` | `exposures`, `batch_size`, `seed`, `device`, `stream` |
| [predict and integrate](../configs/predict.yaml) | `checkpoint`, `coordinates`, `output` and [molecular inputs](molecular_preparation.md) | `weights`, `device`, `protein_indices`, `ligand_indices`, `flow_time` for prediction and `steps` for integration |
| [evaluate](../configs/evaluate.yaml) | `checkpoint`, `graph`, `graph_ligand`, `evaluation_bank` and `output` | `weights`, `device` |

The [training template](../configs/train.yaml) includes a `prepare` section so you can run both stages with the same file. Use `--resume` to restart training with the original file unchanged.

See [study settings](reproducibility.md) and [archived configurations](../configs/manuscript/) for the parameters used in the paper.
