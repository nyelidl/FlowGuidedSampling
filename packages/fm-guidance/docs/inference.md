# Predict motion across frames

For a trajectory with a fixed topology, load the [model](model_loading.md) and prepare the [system](molecular_preparation.md) once. Pass one pair of coordinate arrays per frame in a common Cartesian frame, in Å.

```python
for protein_positions, ligand_positions in frames:
    field = model.predict(system, protein_positions, ligand_positions, flow_time=0.0)
    print(field.atomic_rms_speed)
```

Use `flow_time=0.0` to treat each MD frame as a new starting point. The field follows changes in both the receptor and the ligand.

## Move the ligand in virtual flow time

- `model.virtual_step` applies one translation, rotation and torsion update.
- `model.integrate` holds the receptor fixed and advances from 0 to 1 in equal steps. It evaluates the field at the start of each step.

Check the resulting poses for steric clashes before using them as MD inputs. See the [Python API](python_api.md) for array layouts and [Guidance vectors](guidance_vectors.md) for units.
