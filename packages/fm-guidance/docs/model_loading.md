# Models and weights

Load the checkpoint once and reuse the model across frames. This example uses the pretrained M2-Large checkpoint in the [5TI7 case directory](../../../docs/5ti7.md).

```python
from fm_guidance import GuidanceModel

model = GuidanceModel.from_checkpoint("inputs/epoch_0400.pt", device="cpu", weights="ema")
```

For an NVIDIA GPU, set `device="cuda:0"`. The model uses FP32 for inference. For training, choose `fp32` or, on a compatible CUDA device, `bf16`.

| Checkpoint | Weight choice |
| --- | --- |
| M2-Large, pretrained | `ema` uses the exponential moving average |
| TA-M2, fine-tuned | `raw` uses the parameters from the selected update |

When you omit `weights`, the loader selects `raw` for checkpoints with a `run` key and `ema` otherwise. Both `model` and `ema` state dictionaries must match the 36,023,298-parameter M2-Large architecture with decoder sigma scaling disabled.

Only load checkpoints, graphs and molecular files from trusted sources. They can contain serialized Python objects. For the 5TI7 checkpoint, [check the SHA-256 digest](../checkpoints/) against the [model manifest](../models/MODEL_MANIFEST.yaml).
