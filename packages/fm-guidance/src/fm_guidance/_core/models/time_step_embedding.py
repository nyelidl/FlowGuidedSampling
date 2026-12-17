"""Sinusoidal embeddings of dimensionless flow time."""

import math

import torch


def sinusoidal_embedding(timesteps, embedding_dim, max_positions=10000):
    """Emit the sine channels, cosine channels and any trailing zero."""
    if timesteps.ndim != 1 or embedding_dim < 0:
        raise ValueError("Expected one flow time per row and a nonnegative dimension")
    half = embedding_dim // 2
    channel = torch.arange(half, dtype=torch.float32, device=timesteps.device)
    frequency = torch.exp(channel * (-math.log(max_positions) / max(half - 1, 1)))
    phase = timesteps.float()[:, None] * frequency
    embedding = torch.cat((phase.sin(), phase.cos()), dim=-1)
    if embedding_dim % 2:
        embedding = torch.nn.functional.pad(embedding, (0, 1))
    return embedding


def get_timestep_embedding(embedding_type, embedding_dim, embedding_scale=10000):
    if embedding_type != "sinusoidal":
        raise ValueError(f"Unsupported flow-time embedding {embedding_type!r}")

    def embed(time):
        return sinusoidal_embedding(time * embedding_scale, embedding_dim)

    return embed
