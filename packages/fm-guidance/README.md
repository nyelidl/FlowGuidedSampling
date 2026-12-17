# FM-Guidance

FM-Guidance is the model component of [FlowGuidedSampling](../../README.md). It predicts how each ligand heavy atom could move in its current protein environment. [PaCS-Q](../pacs-q/) uses these predictions to rank frames in FM-PaCS-MD. [FM-SMD](../fm-smd/) uses them to steer the ligand.

## Predict a field

The [5TI7 example](../../docs/5ti7.md) includes a pretrained model, a prepared protein–ligand complex and a starting frame. [Inspect the prediction](docs/quickstart.md) to see the 25 atomic vectors for this ligand.

For your own complex, [prepare the molecular inputs](docs/molecular_preparation.md) and set the paths and device in [predict.yaml](configs/predict.yaml). Activate your [environment](docs/installation.md) and run the following from `packages/fm-guidance`.

```sh
fm-guidance predict --config configs/predict.yaml
```

Open `runs/guide.npz` to read the [atomic vectors](docs/guidance_vectors.md) and atom indices. To predict a field for each frame of a trajectory, use the [Python API](docs/python_api.md).

## Train or adapt a model

- [Train from scratch](docs/training.md) on a collection of complexes.
- [Fine-tune a pretrained model](docs/finetuning.md) with a bound structure of your target.
- [Review the study settings](docs/reproducibility.md) for the training data, sampling procedure and model parameters.

[Commands](docs/command_line.md) · [Configuration](docs/configuration.md) · [Examples](examples/) · [Troubleshooting](docs/troubleshooting.md)

[Cite FlowGuidedSampling](https://doi.org/10.26434/chemrxiv.15014108/v1) · [Model references](CITATION.cff) · [Software credits](docs/third_party_components.md)

[MIT license](LICENSE) · [Third-party notices](THIRD_PARTY_NOTICES.md)
