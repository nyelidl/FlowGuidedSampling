# Map model atoms to OpenMM particles

For [5TI7](../examples/5ti7/README.md), use the supplied `inputs/atom_map.json`.
For a new system, create this file from the same AMBER topology you specify
in `system.topology`. All indices start at zero and refer to OpenMM particles.

## Match the model's atom order

For each receptor node in the graph, find the corresponding residue in the
topology and record its N, Cα and C indices. For the ligand, follow the
heavy-atom order in the SDF and cached RDKit molecule. Check symmetric
groups against the original atom identities. Two equivalent atoms can
have the same element and bonding pattern even when their indices are swapped.

| JSON key | What to include |
| --- | --- |
| `topology_sha256` | SHA-256 digest of the AMBER topology file |
| `protein_indices` | One `[N, CA, C]` row per receptor node, in graph order |
| `protein_chain_atom_indices` | One list per bonded protein molecule, including hydrogens, mapped residues and frame anchors |
| `protein_backbone_indices` | At least 24 Cα indices for the [protein frame](METHOD.md), in search order |
| `ligand_heavy_indices` | Ligand heavy atoms in SDF order |
| `ligand_all_indices` | All particles of the target ligand, including hydrogens |
| `extra_groups` | Optional list of additional molecules to include in the solute trajectory, such as a cofactor |

To calculate the digest for `inputs/system.prmtop`, run this command from
the run directory.

```sh
python -c 'import hashlib; print(hashlib.file_digest(open("inputs/system.prmtop", "rb"), "sha256").hexdigest())'
```

## Keep molecules whole

Each protein, ligand or extra group must be a single bonded molecule.
Assign each particle to just one of these groups. The three sets of frame
anchors must lie on one protein molecule in the same periodic image.

At startup, FM-SMD checks the topology digest, residue triplets, indices,
ligand elements and bonds against the supplied files. At each field update,
it reconstructs whole molecules from their bonds and chooses the periodic
image closest to each molecule's previous position. The restraint measures
ligand displacement from the moving reference using the minimum image.
