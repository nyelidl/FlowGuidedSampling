# Fine-tune a model for one target

Start with a pretrained [M2-Large checkpoint](model_loading.md) and a bound structure of your target. Reserve separate poses for [evaluation](reproducibility.md#ta-m2).

1. [Prepare the complex](molecular_preparation.md#prepare-data-for-training) with `blocks: 0`.
2. In [finetune.yaml](../configs/finetune.yaml), set `system` to the target ID in your manifest. Point `graphs` and `paths` to the prepared directories. Set `checkpoint`, `evaluation_bank`, `device` and a new `output` directory.
3. Run the command from `packages/fm-guidance`.

```sh
fm-guidance finetune --config configs/finetune.yaml
```

The default run uses 3,000 training poses in batches of two. For a single update, set `exposures: 2`, `batch_size: 2` and `warmup_updates: 1`. To reuse a set of training poses, set `stream` to the corresponding NPZ file.

## Use the result

Load `latest.pt` from the output directory with `weights="raw"`. Open `held_out_guidance.csv` to see [how each evaluation pose changed](command_line.md#read-the-evaluation).

In Python, `fm_guidance.finetuning.finetune(config_mapping)` returns the path to `latest.pt`. The command-line version also evaluates the model on the held-out poses.
