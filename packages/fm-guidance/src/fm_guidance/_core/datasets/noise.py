"""Construct supervised flow examples from explicit conformer perturbations."""

import numpy as np
import torch

from .data_utils import modify_conformer, set_time


class NoiseTransform:
    """Interpolate from an exterior perturbation to the reference conformer."""

    def __init__(self, t_to_sigma=None, no_torsion=False, all_atom=False):
        self.no_torsion = no_torsion
        self.all_atom = all_atom

    def apply_noise(self, data, t_tr, t_rot, t_tor, *, tr_update, rot_update, torsion_updates):
        pos = data["ligand"].pos
        translation = torch.as_tensor(tr_update, dtype=pos.dtype, device=pos.device).reshape(1, 3)
        rotation = torch.as_tensor(rot_update, dtype=pos.dtype, device=pos.device).reshape(1, 3)
        if self.no_torsion:
            angles = np.empty(0)
            torsion_step = None
        else:
            if isinstance(torsion_updates, torch.Tensor):
                torsion_updates = torsion_updates.detach().cpu().numpy()
            angles = np.asarray(torsion_updates, dtype=np.float64)
            angles = (angles + np.pi) % (2 * np.pi) - np.pi
            torsion_step = (1 - t_tor) * angles

        modify_conformer(data, (1 - t_tr) * translation, (1 - t_rot) * rotation, torsion_step)
        set_time(data, t_tr, t_rot, t_tor, 1, self.all_atom, pos.device)
        data.u_tr = -translation
        data.u_rot = -rotation
        data.u_tor = torch.as_tensor(-angles, dtype=pos.dtype, device=pos.device)
        return data
