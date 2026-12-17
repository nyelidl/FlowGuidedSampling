# Six FM-PaCS-MD trajectories

[Download the full-resolution movie](https://github.com/nyelidl/FlowGuidedSampling/releases/download/v1.0.0-beta.1/pacs-md-six.mp4) · [Return to the overview](../../README.md#six-fm-pacs-md-trajectories)

Follow the ligand’s carbon atoms in **teal** (FM, top row) or **gold** (FT-FM, bottom row). The **red-orange** carbons mark the crystal pose. The top row shows three complexes from pretraining. The bottom row shows three new ligands after fine-tuning on one bound structure per target.

## Which runs are shown?

Each panel shows the closest match to the crystal pose among five replicates. The clip pauses at that replicate’s minimum selected RMSD. The final column gives its RMSD at cycle 100.

| Complex | Model | Replicate | Initial RMSD (Å) | Minimum selected RMSD (Å) | Cycle shown at pause | Final RMSD (Å) |
|:---|:---|---:|---:|---:|---:|---:|
| 5E73 | FM | 3 | 16.34 | 0.50 | 82 | 0.83 |
| 1O3H | FM | 2 | 20.45 | 1.11 | 98 | 1.36 |
| 4B2L | FM | 1 | 15.17 | 1.73 | 61 | 3.00 |
| 5A5Q | FT-FM | 2 | 20.33 | 0.52 | 100 | 0.52 |
| 3KAF | FT-FM | 2 | 20.54 | 0.81 | 63 | 1.53 |
| 45TX | FT-FM | 2 | 27.94 | 0.55 | 89 | 2.16 |

## How to read the motion

Each clip follows the selected MD segments. The receptor Cα atoms define the alignment to the crystal structure for both protein and ligand. The first and last ligand poses use the recorded coordinates, with smooth transitions between frames.

Each camera stays fixed. The clips play at different speeds so all six pause together. Use the cycle numbers to compare progress across panels.
