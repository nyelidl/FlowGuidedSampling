# FlowGuidedSampling v1.0.0-beta.1

**FlowGuidedSampling** is a Python toolkit that uses flow matching to guide molecular dynamics simulations of protein–ligand binding.

[Install](#install) · [Run 5TI7](#run-5ti7) · [Model and inputs](https://github.com/nyelidl/FlowGuidedSampling/releases/tag/v1.0.0-beta.1) · [User guides](#user-guides) · [Citation](#citation)

![In 5TI7, the purple ligand rotates as it approaches the orange crystal pose. The cycle number and RMSD update as it moves.](docs/media/5ti7-guided.gif)

*5TI7, FM-PaCS-MD, replicate 1.* The purple filaments show the directions predicted for the ligand’s 25 heavy atoms. The animation pauses at the closest match to the crystal pose (orange), with a minimum selected RMSD of **0.39 Å** at cycle 91. The final RMSD at cycle 100 was **1.30 Å**. Rendered with Blender Cycles.

[FM-Guidance](packages/fm-guidance/) predicts a direction of motion for each ligand heavy atom. You can use these predictions in two ways.

- In **FM-PaCS-MD**, [PaCS-Q](packages/pacs-q/) ranks frames from short, unbiased MD trajectories and selects one to start the next cycle. In the 5TI7 simulation above, one prediction per cycle ranked 250 frames from five 10 ps trajectories.
- In **[FM-SMD](packages/fm-smd/)**, a moving restraint steers the ligand along the predicted directions. The model updates these directions as the ligand moves.

## Two routes into the same pocket

Starting from the same 5TI7 structure, we ran PaCS-Q with two selection rules. By cycle 40, distance guidance and FM-PaCS-MD had both brought the ligand close to the pocket center, but the poses differed sharply.

| Selection rule | Distance to pocket center | Ligand RMSD from the crystal pose |
|:--|--:|--:|
| Distance | 2.41 Å | 6.91 Å |
| Flow matching | 2.16 Å | **0.66 Å** |

Across five paired runs, the median final ligand RMSD was **2.75 Å** with FM-PaCS-MD and **6.50 Å** with distance guidance. The pretraining set included 5TI7.

## Six FM-PaCS-MD trajectories

![The top row shows FM in teal for 5E73, 1O3H and 4B2L. The bottom row shows FT-FM in gold for 5A5Q, 3KAF and 45TX.](docs/media/pacs-md-six.gif)

Follow the moving ligand against the **red-orange** crystal pose. The top row uses the **pretrained model** (FM, teal). The bottom row uses a model **fine-tuned on one bound structure** per target (FT-FM, gold). Playback speeds vary so that all six trajectories pause at their minimum selected RMSD.

## Install

The FlowGuidedSampling installer sets up all three components in one Python environment. With `--example`, it also downloads the **pretrained M2-Large checkpoint** (`epoch_0400.pt`) and 5TI7 inputs from the [GitHub release](https://github.com/nyelidl/FlowGuidedSampling/releases/tag/v1.0.0-beta.1). Sign in with `gh auth login` before downloading.

```sh
git clone https://github.com/nyelidl/FlowGuidedSampling.git
cd FlowGuidedSampling
```

| Platform | Install with 5TI7 | Activate the environment |
|:--|:--|:--|
| Linux x86-64 · NVIDIA GPU | `python3.13 install.py --cuda --example` | `source .venv-cuda/bin/activate` |
| Linux x86-64 · CPU | `python3.13 install.py --example` | `source .venv/bin/activate` |
| Apple Silicon · CPU | `python3.12 install.py --example` | `source .venv/bin/activate` |

`--cuda` selects a build for your NVIDIA driver and GPU. If you already have the ZIP, pass its path after `--example`. For the software alone, omit `--example`. See the [installation guide](docs/installation.md) for prerequisites, pip commands and CUDA options.

## Run 5TI7

With `--example`, the installer runs FM-Guidance and saves the 25 predicted vectors in `results/prediction.npz` inside the example directory. Activate the environment and run both methods from the same structure. PaCS-Q runs one 0.2 ps cycle of FM-PaCS-MD. FM-SMD steers the ligand for 1 ps.

**NVIDIA GPU**

```sh
cd runs/5ti7-cuda
pacs_q_fm --config pacsq-smoke-cuda.yaml
fm-smd run --config fm-smd-smoke-cuda.yaml
python ../../examples/check_5ti7.py . --sampling
```

**CPU**

```sh
cd runs/5ti7
pacs_q_fm --config pacsq-smoke.yaml
fm-smd run --config fm-smd-smoke.yaml
python ../../examples/check_5ti7.py . --sampling
```

The last command checks that both simulations finished and used the same initial prediction. The [5TI7 guide](docs/5ti7.md) shows where to find the selected pose, trajectory and steering data.

## User guides

| Component | Task | Guide |
|:--|:--|:--|
| [PaCS-Q](packages/pacs-q/) | Run FM-PaCS-MD or choose another selection rule | [User manual](packages/pacs-q/docs/USER_MANUAL_EN.md) |
| [FM-Guidance](packages/fm-guidance/) | Predict atomic directions | [First prediction](packages/fm-guidance/docs/quickstart.md) · [Python API](packages/fm-guidance/docs/python_api.md) |
| [FM-Guidance](packages/fm-guidance/) | Train or adapt a model | [Prepare inputs](packages/fm-guidance/docs/molecular_preparation.md) · [Pretrain](packages/fm-guidance/docs/training.md) · [Fine-tune](packages/fm-guidance/docs/finetuning.md) |
| [FM-SMD](packages/fm-smd/) | Steer a ligand | [Map atoms](packages/fm-smd/docs/ATOM_MAP.md) · [Set the bias](packages/fm-smd/docs/METHOD.md) · [Run 5TI7 for 5 ns](packages/fm-smd/examples/5ti7/) |

To prepare AMBER topology and coordinate files for your own system, try the [DFDD Protein–Ligand Input Generator](https://github.com/nyelidl/DFDD_GEN), a companion to the [DFDD host–guest docking workflow](https://doi.org/10.1021/acs.jcim.5c02852).

## Citation

If you use FlowGuidedSampling in your research, please cite the following preprint.

Lian Duan, Kowit Hengphasatporn and Yasuteru Shigeta. [Guiding enhanced sampling with local predictions from generative models](https://chemrxiv.org/doi/full/10.26434/chemrxiv.15014108/v1). *ChemRxiv* (2026), version 1. [doi:10.26434/chemrxiv.15014108/v1](https://doi.org/10.26434/chemrxiv.15014108/v1)

[Citation metadata](CITATION.cff) · [PaCS-Q method](https://doi.org/10.1021/acs.jctc.5c00169) · [PaCS-Q toolkit](https://doi.org/10.1021/acs.jcim.5c00936) · [MIT license](LICENSE) · [Component notices](docs/installation.md#component-notices)
