"""Build the C-alpha vector field used by the published checkpoints."""

from .vector_field import VectorField


def get_vector_field(args):
    if args.all_atoms or args.scale_by_sigma or args.tanh_out or args.embedding_type != "sinusoidal":
        raise ValueError("This vector field expects C-alpha graphs and sinusoidal time embeddings")
    return VectorField(args)
