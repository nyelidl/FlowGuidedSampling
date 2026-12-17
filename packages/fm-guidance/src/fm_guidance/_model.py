"""Published checkpoint configuration and EMA state handling."""

from types import SimpleNamespace

import torch
from torch import nn
from torch.optim.swa_utils import AveragedModel, get_ema_multi_avg_fn

from ._core.models.get_model import get_vector_field


def model_args():
    """Return the C-alpha architecture used by the epoch-400 checkpoints."""
    return SimpleNamespace(
        ns=60,
        nv=12,
        num_conv_layers=6,
        max_radius=5.0,
        cross_max_distance=80.0,
        dynamic_max_cross=True,
        sigma_embed_dim=64,
        distance_embed_dim=64,
        cross_distance_embed_dim=64,
        embedding_type="sinusoidal",
        embedding_scale=1_000,
        dropout=0.1,
        no_torsion=False,
        all_atoms=False,
        scale_by_sigma=False,
        tanh_out=False,
    )


class Network(nn.Module):
    def __init__(self, ema_decay=0.999):
        super().__init__()
        self.model = get_vector_field(model_args())
        parameter_count = sum(tensor.numel() for tensor in self.model.parameters())
        if parameter_count != 36_023_298:
            raise RuntimeError(f"Expected 36,023,298 model parameters, found {parameter_count:,}")
        self.ema = AveragedModel(self.model, multi_avg_fn=get_ema_multi_avg_fn(ema_decay))
        self.ema.requires_grad_(False)


def read_checkpoint(path):
    """Load a trusted checkpoint, including optimizer and random-generator state."""
    checkpoint = torch.load(path, map_location="cpu", weights_only=False)
    if checkpoint.get("run_config", {}).get("sigma_scaling", False):
        raise ValueError("Expected a checkpoint trained with sigma scaling disabled")
    return checkpoint
