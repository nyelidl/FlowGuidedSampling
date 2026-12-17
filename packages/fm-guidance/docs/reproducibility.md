# Training data and study settings

## Dataset and inputs

The study used the small-molecule subset of [HiQBind](https://doi.org/10.6084/m9.figshare.27430305). Complexes that shared a PDB entry, protein family or ligand scaffold stayed together during splitting (seed 42). MMseqs2 used 40% sequence identity and 80% coverage.

Before graph and pose screening, the dataset contained 2,000 training, 206 validation, 201 independent test and 267 reserve systems. After screening, 1,919 complexes remained in the training set.

### Prepare a manifest

Create `data/train_effective.csv` with a unique `id` and a `source_dir` for each training complex. For new structures, include `resolution` and optionally `uniprot`. Follow the HiQBind naming convention, with a lowercase PDB ID in `<pdbid>_<ligand>_<chain>_<residue number>`.

Place the following files in `<raw>/<pdbid>/<id>/`.

```text
<id>_protein.pdb
<id>_protein_refined.pdb
<id>_ligand_refined.sdf
<id>_ligand.pdb
<id>_hetatm.pdb
```

Preparation starts from the co-crystal structure. To reuse screened exit paths, set `verified_paths` to the directory containing `<id>.json` for each complex. The program checks geometric clearance along each rigid exit path.

### Supply receptor features

Each receptor residue uses N/Cα/C coordinates and 1,280 ESM-2 features from layer 33. For cached embeddings, name each chain file `<SHA-256 of the sequence>.pt`. To calculate them locally, install the [training extra](installation.md) and point `esm_weights` to `esm2_t33_650M_UR50D.pt`. ESM-2 processes up to 1,022 residues at a time and caches the embeddings in half precision.

## M2-Large

The model has six tensor-product layers with 60 scalar and 12 vector channels, totaling 36,023,298 trainable parameters. Decoder sigma scaling is off. The loss averages squared vector errors over ligand heavy atoms, then over complexes.

Each 20-epoch block contains four near-native, seven local, six intermediate and three entrance poses per complex. Ten poses use flow time zero and ten use continuously sampled times. Preparation checks ligand geometry and screens 41 intermediate states for a minimum heavy-atom separation of 1.5 Å. If a later block exhausts its proposals, it can reuse a pose from block 0 for the same complex, category and flow-time group.

| Setting | Pretraining | Target-specific fine-tuning |
| --- | --- | --- |
| Optimizer | AdamW | AdamW |
| Learning rate | 0.0005 | 0.0005 |
| Weight decay | 0.0001 | 0.0001 |
| Gradient clipping | 0.5 | 0.5 |
| Batch size | 4, with two gradient accumulation steps | 2 |
| Warmup before cosine decay | 2,000 updates | 50 updates |
| EMA decay | 0.999 | 0.999 |
| Seed | 42 | 42 |
| Weights used for evaluation | EMA at epoch 400 | Raw after 3,000 exposures |

Pretraining used FP32 and ran for 500 epochs, with 120,000 optimizer updates and 959,500 accepted examples, including 137 replays. Validation selected the [epoch 400 checkpoint](../checkpoints/). See [training](training.md) for how to resume a run.

### Validate a model

Set `paths.validation_manifest` to a CSV with `id` and `bank` columns. Each `bank` points to an NPZ containing `positions_A`, `time`, `u_tr`, `u_rot`, `u_tor` and `u_atomic`. Run `prepare` with a separate validation manifest and at least one block to generate these files. Make sure the corresponding graphs are available under `paths.graphs`. Use the same validation poses for every checkpoint you compare.

## TA-M2

Fine-tuning initializes the trainable model and its moving average with the pretrained EMA weights, then resets the averaging count. Each target uses 3,000 examples over 1,500 updates. The training set contains 600 near-native, 1,050 local, 900 intermediate and 450 entrance poses. Half of each category uses flow time zero.

Each example has a deterministic seed. If all proposed poses fail the accessibility filter, the sampler can reuse an accepted pose from the same category and flow-time group. A shorter run uses the first part of the same sequence, so the proportions can vary.

### Evaluate held-out poses

Set `evaluation_bank` to a separate NPZ file. Use ligand heavy atoms in model order and the centered ForceFM graph frame for both sets of coordinates.

| Array | Contents |
| --- | --- |
| `initial_positions_A` | Starting poses in Å, shape `(poses, heavy atoms, 3)` |
| `crystal_native_positions_A` | Crystal pose in Å, shape `(heavy atoms, 3)` |
| `region` | Optional string label for each pose |

To reuse a training sequence, set `stream` to a single NPZ with the same fields as the validation files. Otherwise `finetune` generates new training examples and excludes held-out poses. The [evaluation report](command_line.md#read-the-evaluation) compares two virtual updates on the fixed receptor.
