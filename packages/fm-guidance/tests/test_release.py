"""Tests for an installed release. Supply a trusted fixture directory for inference."""
import os
import subprocess
import sys
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pytest

from fm_guidance import GuidanceModel


def test_cli_version_and_commands():
    base = [sys.executable, '-m', 'fm_guidance.cli']
    assert subprocess.check_output([*base, '--version'], text=True).strip() == f'fm-guidance {version("FM-Guidance")}'
    help_text = subprocess.check_output([*base, '--help'], text=True)
    for name in ('prepare', 'train', 'finetune', 'predict', 'integrate', 'evaluate'):
        assert name in help_text


def test_checkpoint_prediction():
    directory = os.environ.get('FM_GUIDANCE_TEST_FIXTURE')
    if not directory:
        pytest.skip('Supply FM_GUIDANCE_TEST_FIXTURE with trusted checkpoint and reference files')
    root = Path(directory)
    model = GuidanceModel.from_checkpoint(root / 'model.pt', device='cpu', weights='ema')
    system = model.prepare_system(graph=root / 'graph.pt', graph_ligand=root / 'mol.pt')
    with np.load(root / 'cases.npz') as data:
        prediction = model.predict(system, data['p'][0], data['q'][0])
        np.testing.assert_allclose(prediction.atomic_velocity, data['velocity'][0], atol=1e-4, rtol=1e-5)


def test_5ti7_prediction():
    """Compare the public Python API with the field saved by the installer."""
    directory = os.environ.get('FGS_5TI7')
    if not directory:
        pytest.skip('Set FGS_5TI7 to the prepared 5TI7 example directory')
    case = Path(directory)
    inputs = case / 'inputs'
    model = GuidanceModel.from_checkpoint(inputs / 'epoch_0400.pt', device='cpu', weights='ema')
    system = model.prepare_system(graph=inputs / 'heterograph.pt',
                                  graph_ligand=inputs / 'rdkit_ligand.pt')
    with np.load(inputs / 'frame.npz', allow_pickle=False) as frame:
        prediction = model.predict(system, frame['protein_positions'], frame['ligand_positions'])
    assert prediction.weights == 'ema' and prediction.flow_time == 0.0
    assert not prediction.near_zero and prediction.atomic_velocity.shape == (25, 3)
    assert np.isfinite(prediction.atomic_velocity).all()
    with np.load(case / 'results/prediction.npz', allow_pickle=False) as saved:
        np.testing.assert_array_equal(prediction.ligand_indices, saved['ligand_indices'])
        np.testing.assert_allclose(prediction.atomic_velocity, saved['atomic_velocity'], atol=1e-4, rtol=1e-5)
