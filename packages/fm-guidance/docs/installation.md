# Set up FM-Guidance for training and prediction

The [FlowGuidedSampling installer](../../../docs/installation.md) sets up FM-Guidance for training and prediction alongside PaCS-Q and FM-SMD. It selects matching PyTorch and PyTorch Geometric binaries. Add `--example` to download the [5TI7 inputs and pretrained model](../../../docs/5ti7.md).

## Install FM-Guidance on its own

Use Python 3.11 or later with compatible builds of PyTorch, torch-cluster and torch-scatter. Activate your environment and run these commands from `packages/fm-guidance`.

```sh
python -m pip install .
python -m pip check
fm-guidance --version
```

To generate ESM-2 features locally, use `python -m pip install '.[train]'` for the first command.

## Develop and test locally

```sh
python -m pip install -e '.[train,dev]'
python -m pytest tests
```

To compare the Python API with the field saved by the [5TI7 walkthrough](../../../docs/5ti7.md), run this command from `packages/fm-guidance` after completing step 1.

```sh
FGS_5TI7=../../runs/5ti7 python -m pytest tests/test_release.py -k 5ti7
```

For a regression test against your own reference field, set `FM_GUIDANCE_TEST_FIXTURE` to a trusted directory containing `model.pt`, `graph.pt`, `mol.pt` and `cases.npz`. The test compares the EMA prediction for the first protein and ligand coordinates (`p[0]`, `q[0]`) with `velocity[0]` from the same NPZ file.
