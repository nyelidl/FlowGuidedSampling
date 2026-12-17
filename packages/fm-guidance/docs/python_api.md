# Python API

Load a model once and reuse the prepared system for each [trajectory frame](inference.md). This example runs from a [5TI7 case directory](../../../docs/5ti7.md).

```python
import numpy as np
from fm_guidance import GuidanceModel

model = GuidanceModel.from_checkpoint("inputs/epoch_0400.pt", weights="ema")
system = model.prepare_system(
    graph="inputs/heterograph.pt",
    graph_ligand="inputs/rdkit_ligand.pt",
)
with np.load("inputs/frame.npz") as frame:
    prediction = model.predict(system, frame["protein_positions"], frame["ligand_positions"])
print(prediction.atomic_velocity.shape)  # (25, 3)
```

| Method | Use |
| --- | --- |
| `GuidanceModel.from_checkpoint(checkpoint, device="cpu", weights=None)` | Load a trusted [checkpoint](model_loading.md) with EMA or raw weights. |
| `model.prepare_system(...)` | Build a `PreparedSystem` from a [PDB, SDF and ESM features](molecular_preparation.md) or a cached graph and RDKit molecule. |
| `model.predict(system, protein_positions, ligand_positions, flow_time=0.0)` | Get a `Prediction` for the current coordinates at a flow time from 0 to 1. |
| `model.virtual_step(..., flow_time=0.0, step_size=0.05)` | Get the updated ligand coordinates in model order and the prediction used for the step. |
| `model.integrate(..., steps=200)` | Get a `FlowTrajectory` from flow time 0 to 1 with the receptor held fixed. |

## Coordinates and mapping

Pass finite NumPy arrays or PyTorch tensors with shape `(atoms, 3)` in Å. Both arrays must use the same right-handed Cartesian frame. They can have different numbers of atoms. The model reads tensors without autograd and returns NumPy arrays on the CPU.

When your simulation uses a different atom order, pass zero-based maps to `prepare_system`.

- `protein_indices` has shape `(residues, 3)`. Each row selects N, Cα and C for one residue in receptor graph order. The default for PDB input follows `ATOM` records in the first model. For a cached graph without a PDB, pack the coordinates as consecutive N/Cα/C triplets.
- `ligand_indices` maps each ligand heavy atom in model order to its row in `ligand_positions`. The default assumes heavy atoms in the order RDKit retains from the SDF. If the array includes hydrogens, provide an explicit map.
- `system.torsion_edges` has shape `(T, 2)` in model heavy-atom order. The directed bonds and rotating fragments follow the ForceFM torsion convention.

Keep the receptor identity, ligand bonds and atom order fixed across frames. The model uses your coordinates directly, without fitting them to a reference structure. Under periodic boundary conditions, make molecules whole and image the ligand with the receptor. To compare displacements, fit each candidate protein to the parent protein and apply that transformation to the entire candidate, including the ligand.

## Results

`Prediction` contains the [motion vectors](guidance_vectors.md), atom maps, torsion edges, selected weights, flow time and units. The vectors use the axes of your input coordinates. Invalid shapes, indices, coordinates or flow times raise `ValueError`. Nonfinite model outputs raise `FloatingPointError`.

`atomic_rms_speed` is the Frobenius norm of the atomic field divided by √N, where N counts ligand heavy atoms. If it is at most 10⁻⁶ Å per unit flow time, `near_zero` is true. The model returns the original field. Check this flag before normalizing the vectors.

A single `virtual_step` updates the pose through translation, rotation and torsion. For a full integration, `FlowTrajectory.ligand_positions` has shape `(steps + 1, N, 3)` and includes the initial pose. `FlowTrajectory.times` gives the flow time for each pose.

## Reusing features

The prepared system stores residue identities, 1,280 ESM-2 features per residue, molecular features, bond edges and torsion masks in memory. Each prediction updates the receptor center, backbone vectors, neighboring residues, distance features and ligand–receptor contacts from the current coordinates.
