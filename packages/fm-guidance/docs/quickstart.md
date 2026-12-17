# Predict atomic motion

## Inspect the 5TI7 prediction

With `--example`, the [FlowGuidedSampling installer](../../../docs/5ti7.md) runs the model on the starting structure. In `runs/5ti7` or `runs/5ti7-cuda`, open the result with NumPy.

```python
import numpy as np

with np.load("results/prediction.npz") as field:
    vectors = field["atomic_velocity"]
    print(vectors.shape)  # (25, 3)
    print(field["ligand_indices"][0], vectors[0])
```

Each row describes one ligand heavy atom. The second line of output pairs the first vector with its atom index in the input coordinates. See [Guidance vectors](guidance_vectors.md) for the units and the translation, rotation and torsion components.

## Predict a field for your own complex

1. Choose a [checkpoint](model_loading.md) and [prepare the receptor and ligand](molecular_preparation.md).
2. Save one frame to `frame.npz` with arrays named `protein_positions` and `ligand_positions`. Both arrays use three columns for x, y and z in Å. With a cached graph, the defaults are N, Cα and C in sequence for each receptor residue in graph order, and ligand heavy atoms in model order.
3. In [predict.yaml](../configs/predict.yaml), set `coordinates` to your NPZ path. Set the checkpoint, device and input paths. For a cached system, replace `protein`, `ligand` and `esm_cache` with `graph` and `graph_ligand`.

Run from `packages/fm-guidance`. The default output is `runs/guide.npz`.

```sh
fm-guidance predict --config configs/predict.yaml
```

With a cached graph and its matching RDKit molecule, you can also run [the example script](../examples/predict_guidance.py) directly.

```sh
python examples/predict_guidance.py epoch_0400.pt graph.pt molecule.pt frame.npz --weights ema --output field.npz
```

If your frame includes hydrogen atoms or uses a different atom order, use [explicit index maps](python_api.md#coordinates-and-mapping) in the YAML file or Python API.
