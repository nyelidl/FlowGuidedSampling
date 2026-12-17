# Model checkpoints

The Python wheels contain the software only. Use the [FlowGuidedSampling installer with `--example`](../../../docs/5ti7.md) to download the pretrained M2-Large checkpoint from the [5TI7 release archive](https://github.com/nyelidl/FlowGuidedSampling/releases/tag/v1.0.0-beta.1).

| Device | Checkpoint path from the repository root |
|---|---|
| CPU | `runs/5ti7/inputs/epoch_0400.pt` |
| NVIDIA GPU | `runs/5ti7-cuda/inputs/epoch_0400.pt` |

The 5TI7 configurations for prediction, FM-PaCS-MD and FM-SMD all use the EMA weights in this checkpoint. To reuse it with another complex, set `checkpoint` to its absolute path. To start a new fine-tuning run, use this checkpoint with the [fine-tuning guide](../docs/finetuning.md). The archive omits the optimizer, scheduler and training history.

To check a local copy, run this command from the case directory and compare the digest with the value below.

```sh
shasum -a 256 inputs/epoch_0400.pt
```

| File | Weights | SHA-256 |
| --- | --- | --- |
| `epoch_0400.pt` | `ema` (default), `raw` | `81422d58d81c5b6cc85a7106c1d7d6cf6388c106bbeb8c6d7c1da13840c829e6` |

See [Models and weights](../docs/model_loading.md) for fine-tuned checkpoints and the [model manifest](../models/MODEL_MANIFEST.yaml) for details of the pretrained weights. Load checkpoints and cached molecular data only from trusted sources. They contain serialized Python objects.
