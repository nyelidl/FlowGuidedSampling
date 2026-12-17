# Use the field in a simulation

Load one `GuidanceModel` per checkpoint and device. Reuse a `PreparedSystem` while the topology is unchanged. Before prediction, make molecules whole across periodic boundaries and place the ligand in the same periodic image as the receptor. Express both arrays in Å and use [atom maps](python_api.md#coordinates-and-mapping) to select the relevant atoms.

## FM-PaCS-MD with PaCS-Q

1. Predict one field at `flow_time=0.0` for the parent configuration.
2. Align each candidate to the parent using the protein atoms. Apply the same transformation to the ligand, then gather its heavy atoms in `prediction.ligand_indices` order.
3. For each candidate, take the dot product of its displacement from the parent with the field. Divide by the field's Frobenius norm and by √N, where N counts ligand heavy atoms. PaCS-Q selects the frame with the largest projection.

The standalone [scoring example](../examples/pacs_q_consumer.py) returns the **negative** projection for use with a minimizer. Choose the lowest value in that script. In PaCS-Q, keep `objective: maximize`.

## FM-SMD

At each steering update, predict a new field and keep the coordinates used for that prediction as the reference. The simulation engine updates the moving frame, computes bias forces and tracks work. The [steering example](../examples/fm_smd_consumer.py) shows two field updates using the same prepared system.

## Try both calculations

Both scripts use small artificial displacements of the same starting frame. Run these commands from `packages/fm-guidance` with the [5TI7 inputs](../../../docs/5ti7.md). For the GPU installation, change the input directory to `../../runs/5ti7-cuda/inputs`.

```sh
inputs=../../runs/5ti7/inputs
python examples/pacs_q_consumer.py "$inputs/epoch_0400.pt" "$inputs/heterograph.pt" "$inputs/rdkit_ligand.pt" "$inputs/frame.npz"
python examples/fm_smd_consumer.py "$inputs/epoch_0400.pt" "$inputs/heterograph.pt" "$inputs/rdkit_ligand.pt" "$inputs/frame.npz"
```

The first script prints three scores. The second prints the field shape, RMS speed and near-zero flag at each update. For an MD run, follow the [5TI7 sampling instructions](../../../docs/5ti7.md).
