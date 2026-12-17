# Prepare a protein–ligand complex

## Start from a PDB and an SDF

- **Receptor.** Use the first model of the PDB. Each modeled residue needs N, Cα and C coordinates.
- **Ligand.** Use an SDF with 3D coordinates, bond orders, stereochemistry and 1–50 heavy atoms.
- **Protein features.** Point `esm_cache` to the per-chain [ESM-2 embeddings](reproducibility.md#supply-receptor-features), or set `esm_weights` to the local ESM-2 checkpoint and install the [training extra](installation.md). In Python you can also pass the embeddings directly.

Set `protein` and `ligand` in [predict.yaml](../configs/predict.yaml), or pass the same paths to `model.prepare_system`. Keep the [coordinate order](python_api.md#coordinates-and-mapping) consistent across frames.

## Reuse a prepared graph

Set `graph` to the cached protein–ligand graph and `graph_ligand` to its matching RDKit molecule. This pair stores the receptor features, ligand atom order and rotatable bonds. You can reuse it for every frame with the same topology.

## Prepare data for training

Set the [manifest and input paths](reproducibility.md#prepare-a-manifest) in [prepare.yaml](../configs/prepare.yaml). Run the preparation command from `packages/fm-guidance`.

```sh
fm-guidance prepare --config configs/prepare.yaml
```

The command checks ligand chemistry and pocket accessibility, then writes graphs, exit paths and blocks of training poses under `work_dir`. For [fine-tuning](finetuning.md), set `blocks: 0` to prepare only the graphs and paths.
