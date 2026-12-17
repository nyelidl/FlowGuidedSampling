# Troubleshooting

| Problem | What to check |
| --- | --- |
| `torch-cluster` or `torch-scatter` fails to load | Install extensions that match your PyTorch and CUDA builds. The [FlowGuidedSampling installer](../../../docs/installation.md) selects compatible versions. |
| Missing ESM features | Use a cache that matches the receptor sequence or supply [local ESM-2 weights](molecular_preparation.md). |
| Graph and ligand disagree | Pair the graph with its original RDKit molecule and check the heavy-atom order. |
| Invalid coordinates or indices | Use finite `(atoms, 3)` arrays in Å. Verify the [N/Cα/C and ligand maps](python_api.md#coordinates-and-mapping) use zero-based indices. |
| Checkpoint keys or shapes differ | Verify the [checksum](../checkpoints/) and [model architecture](model_loading.md). |
| Training will not resume | Restore the original YAML and manifest, including whitespace. Use the same output directory and pass `--resume` on the command line. |
| A 200-step integration differs from an earlier 5TI7 run | Use the [5TI7 inputs](../../../docs/5ti7.md) together to preserve the original stereochemistry, graph and atom order. |
