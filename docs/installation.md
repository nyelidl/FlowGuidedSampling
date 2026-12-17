# Install FlowGuidedSampling

FlowGuidedSampling installs three components in one Python environment. [FM-Guidance](../packages/fm-guidance/) trains models and predicts atomic directions, [PaCS-Q](../packages/pacs-q/) runs FM-PaCS-MD and other trajectory selection methods, and [FM-SMD](../packages/fm-smd/) steers the ligand.

This beta release is tagged `v1.0.0-beta.1` on GitHub. Run `python -m pip show FlowGuidedSampling` in the activated environment to check the installed version (`1.0.0b1`).

The commands below install the software only. Add `--example` to download the [M2-Large checkpoint and 5TI7 inputs](5ti7.md) from the GitHub release.

## Choose your platform

Start in the repository root. You’ll need Python with `venv` and pip, a C++ compiler for ParmEd and an internet connection. On Linux, install the development headers for your Python version. On macOS, install the Xcode Command Line Tools.

| Platform | Install | Activate |
|---|---|---|
| Linux x86-64, NVIDIA GPU | `python3.13 install.py --cuda` | `source .venv-cuda/bin/activate` |
| Linux x86-64, CPU | `python3.13 install.py` | `source .venv/bin/activate` |
| Apple Silicon, CPU | `python3.12 install.py` | `source .venv/bin/activate` |

Use `--venv /path/to/env` to choose another directory. Keep CPU and GPU installations in separate environments. The installer checks the [wheel hashes](../wheels/SHA256SUMS) and runs a short calculation with each package.

Once you activate the environment, you can use the three programs from any directory.

```sh
fm-guidance --version
pacs_q_tool list
fm-smd --help
```

To repeat the checks without reinstalling, run `python install.py --check` from the repository root with the same `--cuda` and `--venv` options you used for installation. Use `python3 install.py --verify-only` to check the local wheel files offline.

## CUDA

Run the installer on the machine that will run the simulation. It uses the first visible GPU. To select a particular device, set `CUDA_VISIBLE_DEVICES` before installation and use the same setting when you run the simulation.

```sh
export CUDA_VISIBLE_DEVICES=0
python3.13 install.py --cuda --example
source .venv-cuda/bin/activate
```

The installer reads the NVIDIA driver and GPU architecture directly. It selects compatible [PyTorch](https://dev-discuss.pytorch.org/t/dropping-volta-support-from-cuda-12-8-binaries-for-release-2-11/3290), [PyG](https://pytorch-geometric.readthedocs.io/en/latest/install/installation.html) and [OpenMM](https://docs.openmm.org/latest/userguide/application/01_getting_started.html) packages and runs a short GPU calculation. An existing environment keeps its compatible CUDA build.

| CUDA version supported by the driver | Default build for a compatible GPU | pip requirements |
|---|---|---|
| 12.6–12.7 | 12.6 | `requirements/linux-cu126.txt` |
| 12.8–12.9 | 12.8 | `requirements/linux-cu128.txt` |
| 13.0 or later | 13.0 | `requirements/linux-cuda.txt` |

GPUs with compute capability 5.0 through 7.4 use CUDA 12.6. Blackwell GPUs require at least 12.8. To select a specific build, use a separate environment, for example `python3.13 install.py --cuda 12.6 --venv .venv-cu126`.

The [GPU example](5ti7.md#gpu) goes in `runs/5ti7-cuda`. CPU runs use `runs/5ti7`.

## Install with pip

Activate a fresh environment and choose the requirements file for your platform. This example uses a Linux CPU. For Apple Silicon, substitute `requirements/macos-cpu.txt`. For NVIDIA GPUs, use the table above.

```sh
python -m pip install -r requirements/linux-cpu.txt
python -m pip check
python examples/check_install.py
```

If your environment already has compatible versions of PyTorch, torch-cluster and torch-scatter, use `python -m pip install -r requirements.txt`. To match the original Linux CPU environment, see the [package versions](../requirements/validated-linux-cpu-versions.txt).

| FlowGuidedSampling component | Python import |
|---|---|
| FM-Guidance 1.0.0rc1 | `fm_guidance` |
| PaCS-Q 2.0.0 | `pacsq` |
| FM-SMD 0.1.0 | `fm_smd` |

## Troubleshooting

| Problem | What to do |
|---|---|
| No compatible CUDA build | Check which GPUs are visible and whether the driver supports CUDA 12.6 or later. For CPU sampling, omit `--cuda`. |
| A PyG extension fails to load | Create a fresh environment with the Python version and requirements file for your platform. |
| ParmEd fails to build on macOS | Check the active SDK and compiler. If set, `SDKROOT` and `DEVELOPER_DIR` should point to your current installation. |
| The download stops | Repeat the same install command. If GitHub CLI cannot access the release, supply the [local ZIP](5ti7.md#use-a-local-zip). |
| AMBER executable missing | Install AMBER or AmberTools separately and add the executable to `PATH`. |
| File locking error | Use a POSIX environment and a filesystem that supports file locking. |

## Component notices

| Component | License information | Attributions |
|---|---|---|
| FM-Guidance | [License](../packages/fm-guidance/LICENSE) | [Notices](../packages/fm-guidance/THIRD_PARTY_NOTICES.md) |
| PaCS-Q | [License](../packages/pacs-q/LICENSE) | [Notices](../packages/pacs-q/THIRD_PARTY_NOTICES.md) |
| FM-SMD | [License](../packages/fm-smd/LICENSE) | [Notices](../packages/fm-smd/THIRD_PARTY_NOTICES.md) |
