"""Receiver-indexed tensor-product convolution and irrep normalization."""

import torch
from e3nn import o3
from torch import nn
from torch_scatter import scatter

from .diffdock import FCBlock, FasterTensorProduct


class LayerNorm(nn.Module):
    """Normalize component power per row, independently for each irrep."""

    def __init__(self, irreps, eps=1e-5):
        super().__init__()
        self.irreps = o3.Irreps(irreps)
        self.eps = eps
        self.weight = nn.Parameter(torch.ones(self.irreps.num_irreps))
        self.bias = nn.Parameter(torch.zeros(sum(m for m, ir in self.irreps if ir.is_scalar())))

    def forward(self, features):
        rows = features.shape[0]
        result = []
        weight_offset = bias_offset = 0
        for (multiplicity, irrep), columns in zip(self.irreps, self.irreps.slices()):
            block = features[..., columns].reshape(rows, -1, multiplicity, irrep.dim)
            if irrep.is_scalar():
                block = block - block.mean(dim=(1, 2), keepdim=True)
            power = block.square().mean(dim=3).mean(dim=(1, 2))
            weight_end = weight_offset + multiplicity
            # Preserve the multiplicity-wise adjoint reduction order under autocast.
            power_per_channel = power[:, None].expand(rows, multiplicity)
            scale = (power_per_channel + self.eps).pow(-0.5) * self.weight[weight_offset:weight_end]
            block = block * scale[:, None, :, None]
            weight_offset = weight_end
            if irrep.is_scalar():
                bias_end = bias_offset + multiplicity
                block = block + self.bias[None, None, bias_offset:bias_end, None]
                bias_offset = bias_end
            result.append(block.flatten(2))
        return torch.cat(result, dim=-1).reshape_as(features)


class TensorProductConv(nn.Module):
    """Compute tensor products per edge and average incoming messages."""

    def __init__(self, input_irreps, edge_irreps, output_irreps, edge_width, dropout, *, fast=False):
        super().__init__()
        self.out_irreps = o3.Irreps(output_irreps)
        if fast:
            self.tp = FasterTensorProduct(input_irreps, edge_irreps, self.out_irreps)
        else:
            self.tp = o3.FullyConnectedTensorProduct(
                input_irreps, edge_irreps, self.out_irreps, shared_weights=False
            )
        self.fc = FCBlock(edge_width, edge_width, self.tp.weight_numel, 2, dropout)
        self.norm = LayerNorm(self.out_irreps)

    def forward(self, nodes, edge_index, edge_features, harmonics, out_nodes=None):
        node_count = nodes.shape[0] if out_nodes is None else out_nodes
        if edge_index.shape[1] == 0:
            return nodes.new_zeros((node_count, self.out_irreps.dim))
        receiver, sender = edge_index
        weights = self.fc(edge_features)
        products = self.tp(nodes[sender], harmonics, weights)
        aggregated = scatter(products, receiver, dim=0, dim_size=node_count, reduce="mean")
        return self.norm(aggregated)
