# Train a model

Use a collection of protein–ligand complexes for pretraining. If you already have a pretrained model and one bound structure, see [target-specific fine-tuning](finetuning.md).

## Prepare the data and train

1. Create a [training manifest](reproducibility.md#prepare-a-manifest) and choose a source of [ESM-2 features](molecular_preparation.md).
2. Edit [train.yaml](../configs/train.yaml). Use the same manifest in `prepare.manifest` and `paths.manifest`. Set `paths.device` to `cpu` or `cuda` and choose a new `paths.output` directory.
3. From `packages/fm-guidance`, run both commands with the same configuration.

```sh
fm-guidance prepare --config configs/train.yaml
fm-guidance train --config configs/train.yaml
```

Each block supplies 20 epochs of poses. The default 25 blocks cover 500 epochs. For a one-epoch run, use [smoke_test.yaml](../configs/smoke_test.yaml) in both commands. Set the paths for one eligible complex and its ESM features. Remove `prepare.verified_paths` if you want to calculate exit paths from the structures.

## Monitor or resume training

Under `paths.output`, follow the loss in `logs/training.csv` and find the latest checkpoint in `checkpoints/periodic/latest.pt`. To track validation loss, set `paths.validation_manifest` to an [independent validation set](reproducibility.md#m2-large) before starting.

To resume, keep the YAML and manifest unchanged and add `--resume` to the training command.

```sh
fm-guidance train --config configs/train.yaml --resume
```

The checkpoint restores model and EMA weights, optimizer and scheduler state, random number generators and the position in the training data.

In Python, the equivalent entry point is `fm_guidance.training.train(config, manifest, graphs, poses, out, resume=False, device="cuda", validation=None)`. Pass the YAML file path as `config`.
