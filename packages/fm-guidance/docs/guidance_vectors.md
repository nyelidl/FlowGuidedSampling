# Guidance vectors

The model combines translation, rotation and torsion into one Cartesian vector per ligand heavy atom. These vectors describe motion in dimensionless flow time. For MD, use them to [score trajectories or define a steering direction](external_integration.md). Physical velocities and forces come from the simulation.

| Prediction field | Shape | Unit |
| --- | --- | --- |
| `translation` | `(3,)` | Å per unit flow time |
| `rotation` | `(3,)` | Axis-angle radians per unit flow time |
| `torsion` | `(T,)` | Radians per unit flow time about directed bonds |
| `atomic_velocity` | `(N, 3)` | Å per unit flow time |

`N` counts ligand heavy atoms and `T` counts directed rotatable bonds. The model computes `atomic_velocity` by applying the kinematic Jacobian at the current ligand coordinates to the three motion components. The Jacobian includes the linearized Kabsch alignment correction after torsional motion.

Vectors use the axes of the input coordinates. Row `i` corresponds to atom `ligand_indices[i]` in the input ligand array. All indices start at zero. See [coordinates and mapping](python_api.md#coordinates-and-mapping) before comparing displacements between frames.
