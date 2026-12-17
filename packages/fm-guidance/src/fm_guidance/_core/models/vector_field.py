"""Equivariant ligand–receptor message passing and conformational velocity heads."""

import torch
from e3nn import o3
from torch import nn
from torch.nn import functional as F
from torch_cluster import radius, radius_graph

from ..datasets.process_mols import lig_feature_dims, rec_residue_feature_dims
from .convolution import TensorProductConv
from .diffdock import AtomEncoder, FCBlock, GaussianSmearing
from .time_step_embedding import get_timestep_embedding


class VectorField(nn.Module):
    def __init__(self, args):
        super().__init__()
        self.ns = ns = args.ns
        self.no_torsion = args.no_torsion
        self.lig_max_radius = args.max_radius
        self.cross_max_distance = args.cross_max_distance
        self.dynamic_max_cross = args.dynamic_max_cross
        time_width = args.sigma_embed_dim
        self.timestep_emb_func = get_timestep_embedding(args.embedding_type, time_width, args.embedding_scale)
        self.sh_irreps = o3.Irreps.spherical_harmonics(1)
        distance_width = args.distance_embed_dim
        cross_width = args.cross_distance_embed_dim
        dropout = args.dropout

        self.activation = nn.ReLU(inplace=True)

        def edge_embedding(width):
            layers = FCBlock(width, ns, ns, 2, dropout)
            layers[1] = self.activation
            return layers

        self.lig_node_embedding = AtomEncoder(ns, lig_feature_dims, time_width)
        self.lig_edge_embedding = edge_embedding(4 + time_width + distance_width)
        self.rec_node_embedding = AtomEncoder(ns, rec_residue_feature_dims, time_width, "esm")
        self.rec_edge_embedding = edge_embedding(time_width + distance_width)
        self.cross_edge_embedding = edge_embedding(time_width + cross_width)

        self.lig_distance_expansion = GaussianSmearing(0.0, self.lig_max_radius, distance_width)
        self.rec_distance_expansion = GaussianSmearing(0.0, 30.0, distance_width)
        self.cross_distance_expansion = GaussianSmearing(0.0, self.cross_max_distance, cross_width)

        irreps = [(ns, "0e"), (args.nv, "1o"), (args.nv, "1e"), (ns, "0o")]
        stages = [o3.Irreps(irreps[:end]) for end in range(1, len(irreps) + 1)]
        lig_layers, rec_layers, lig_to_rec_layers, rec_to_lig_layers = [], [], [], []
        for index in range(args.num_conv_layers):
            input_irreps = stages[min(index, len(stages) - 1)]
            output_irreps = stages[min(index + 1, len(stages) - 1)]
            for layers in (lig_layers, rec_layers, lig_to_rec_layers, rec_to_lig_layers):
                layers.append(
                    TensorProductConv(input_irreps, self.sh_irreps, output_irreps, 3 * ns, dropout, fast=True)
                )
        self.lig_conv_layers = nn.ModuleList(lig_layers)
        self.rec_conv_layers = nn.ModuleList(rec_layers)
        self.lig_to_rec_conv_layers = nn.ModuleList(lig_to_rec_layers)
        self.rec_to_lig_conv_layers = nn.ModuleList(rec_to_lig_layers)

        self.center_distance_expansion = GaussianSmearing(0.0, 30.0, distance_width)
        self.center_edge_embedding = edge_embedding(distance_width + time_width)
        self.final_conv = TensorProductConv(output_irreps, self.sh_irreps, "2x1o+2x1e", 2 * ns, dropout)
        self.tr_final_layer = nn.Sequential(
            nn.Linear(1 + time_width, ns), nn.Dropout(dropout), self.activation, nn.Linear(ns, 1)
        )
        self.rot_final_layer = nn.Sequential(
            nn.Linear(1 + time_width, ns), nn.Dropout(dropout), self.activation, nn.Linear(ns, 1), nn.Identity()
        )

        if not self.no_torsion:
            self.final_edge_embedding = edge_embedding(distance_width)
            self.final_tp_tor = o3.FullTensorProduct(self.sh_irreps, "2e")
            self.tor_bond_conv = TensorProductConv(
                output_irreps, self.final_tp_tor.irreps_out, f"{ns}x0o+{ns}x0e", 3 * ns, dropout
            )
            self.tor_final_layer = nn.Sequential(
                nn.Linear(2 * ns, ns, bias=False), nn.Tanh(), nn.Dropout(dropout),
                nn.Linear(ns, 1, bias=False), nn.Identity()
            )

    def _harmonics(self, displacement):
        return o3.spherical_harmonics(self.sh_irreps, displacement, normalize=True, normalization="component")

    def build_lig_conv_graph(self, data):
        ligand = data["ligand"]
        bonds = data["ligand", "ligand"]
        ligand.node_sigma_emb = self.timestep_emb_func(ligand.node_t["tr"])
        neighbors = radius_graph(ligand.pos, self.lig_max_radius, ligand.batch)
        edges = torch.cat((bonds.edge_index, neighbors), dim=1)
        bond_attr = torch.cat((bonds.edge_attr, bonds.edge_attr.new_zeros((neighbors.shape[1], 4))))
        receiver, sender = edges
        displacement = ligand.pos[sender] - ligand.pos[receiver]
        distances = self.lig_distance_expansion(displacement.norm(dim=-1))
        features = torch.cat((ligand.x, ligand.node_sigma_emb), dim=1)
        edge_features = torch.cat((bond_attr, ligand.node_sigma_emb[receiver], distances), dim=1)
        return features, edges, edge_features, self._harmonics(displacement)

    def build_rec_conv_graph(self, data):
        receptor = data["receptor"]
        receptor.node_sigma_emb = self.timestep_emb_func(receptor.node_t["tr"])
        edges = data["receptor", "receptor"].edge_index
        receiver, sender = edges
        displacement = receptor.pos[sender] - receptor.pos[receiver]
        distances = self.rec_distance_expansion(displacement.norm(dim=-1))
        # Trained columns are residue type, ESM channels, then flow-time channels.
        features = torch.cat((receptor.x, receptor.node_sigma_emb), dim=1)
        edge_features = torch.cat((receptor.node_sigma_emb[receiver], distances), dim=1)
        return features, edges, edge_features, self._harmonics(displacement)

    def build_cross_conv_graph(self, data, cutoff):
        ligand, receptor = data["ligand"], data["receptor"]
        ligand_pos, receptor_pos = ligand.pos, receptor.pos
        if isinstance(cutoff, torch.Tensor):
            ligand_pos = ligand_pos / cutoff[ligand.batch]
            receptor_pos = receptor_pos / cutoff[receptor.batch]
            cutoff = 1.0
        edges = radius(receptor_pos, ligand_pos, cutoff, receptor.batch, ligand.batch, max_num_neighbors=10_000)
        lig_index, rec_index = edges
        displacement = receptor.pos[rec_index] - ligand.pos[lig_index]
        distances = self.cross_distance_expansion(displacement.norm(dim=-1))
        edge_features = torch.cat((ligand.node_sigma_emb[lig_index], distances), dim=1)
        return edges, edge_features, self._harmonics(displacement)

    def build_center_conv_graph(self, data):
        ligand = data["ligand"]
        center = ligand.pos.new_zeros((data.num_graphs, 3))
        center.index_add_(0, ligand.batch, ligand.pos)
        center = center / ligand.batch.bincount(minlength=data.num_graphs)[:, None]
        edges = torch.stack((ligand.batch, torch.arange(ligand.num_nodes, device=ligand.pos.device)))
        displacement = ligand.pos - center[ligand.batch]
        distances = self.center_distance_expansion(displacement.norm(dim=-1))
        edge_features = torch.cat((distances, ligand.node_sigma_emb), dim=1)
        return edges, edge_features, self._harmonics(displacement)

    def build_bond_conv_graph(self, data):
        ligand = data["ligand"]
        bonds = data["ligand", "ligand"].edge_index[:, ligand.edge_mask]
        centers = (ligand.pos[bonds[0]] + ligand.pos[bonds[1]]) / 2
        edges = radius(ligand.pos, centers, self.lig_max_radius, ligand.batch, ligand.batch[bonds[0]])
        displacement = ligand.pos[edges[1]] - centers[edges[0]]
        distances = self.lig_distance_expansion(displacement.norm(dim=-1))
        return bonds, edges, self.final_edge_embedding(distances), self._harmonics(displacement)

    def _message_passing(self, data):
        ns = self.ns
        ligand, lig_edges, lig_attrs, lig_harmonics = self.build_lig_conv_graph(data)
        ligand = self.lig_node_embedding(ligand)
        lig_attrs = self.lig_edge_embedding(lig_attrs)
        receptor, rec_edges, rec_attrs, rec_harmonics = self.build_rec_conv_graph(data)
        receptor = self.rec_node_embedding(receptor)
        rec_attrs = self.rec_edge_embedding(rec_attrs)
        cutoff = self.cross_max_distance
        if self.dynamic_max_cross:
            time = data.complex_t["tr"]
            sigma = 0.1 * time + 8.0 * (1.0 - time)
            cutoff = (3.0 * sigma + 20.0)[:, None]
        cross_edges, cross_attrs, cross_harmonics = self.build_cross_conv_graph(data, cutoff)
        cross_attrs = self.cross_edge_embedding(cross_attrs)
        rec_receivers, rec_senders = rec_edges
        lig_receivers, lig_senders = lig_edges
        cross_lig, cross_rec = cross_edges
        reverse_edges = cross_edges.flip((0,))

        for index, lig_conv in enumerate(self.lig_conv_layers):
            ligand_edge_input = torch.cat((lig_attrs, ligand[lig_receivers, :ns], ligand[lig_senders, :ns]), dim=1)
            lig_intra = lig_conv(ligand, lig_edges, ligand_edge_input, lig_harmonics)
            cross_edge_input = torch.cat((cross_attrs, ligand[cross_lig, :ns], receptor[cross_rec, :ns]), dim=1)
            lig_inter = self.rec_to_lig_conv_layers[index](
                receptor, cross_edges, cross_edge_input, cross_harmonics, out_nodes=ligand.shape[0]
            )
            if index < len(self.lig_conv_layers) - 1:
                receptor_edge_input = torch.cat(
                    (rec_attrs, receptor[rec_receivers, :ns], receptor[rec_senders, :ns]), dim=1
                )
                rec_intra = self.rec_conv_layers[index](receptor, rec_edges, receptor_edge_input, rec_harmonics)
                # Keep directional feature assembly separate so mixed-precision
                # gradients retain the original per-direction accumulation points.
                reverse_features = torch.cat(
                    (cross_attrs, ligand[cross_lig, :ns], receptor[cross_rec, :ns]), dim=1
                )
                rec_inter = self.lig_to_rec_conv_layers[index](
                    ligand, reverse_edges, reverse_features, cross_harmonics, out_nodes=receptor.shape[0]
                )
            ligand = F.pad(ligand, (0, lig_intra.shape[1] - ligand.shape[1])) + lig_intra + lig_inter
            if index < len(self.lig_conv_layers) - 1:
                receptor = F.pad(receptor, (0, rec_intra.shape[1] - receptor.shape[1])) + rec_intra + rec_inter
        return ligand

    def forward(self, data):
        ligand = self._message_passing(data)
        edges, attributes, harmonics = self.build_center_conv_graph(data)
        attributes = torch.cat((self.center_edge_embedding(attributes), ligand[edges[1], :self.ns]), dim=1)
        pose = self.final_conv(ligand, edges, attributes, harmonics, out_nodes=data.num_graphs)
        translation = pose[:, :3] + pose[:, 6:9]
        rotation = pose[:, 3:6] + pose[:, 9:12]
        data.graph_sigma_emb = self.timestep_emb_func(data.complex_t["tr"])

        tr_norm = torch.linalg.vector_norm(translation, dim=1, keepdim=True).clamp_min(1e-6)
        rot_norm = torch.linalg.vector_norm(rotation, dim=1, keepdim=True).clamp_min(1e-6)
        translation = translation / tr_norm * self.tr_final_layer(torch.cat((tr_norm, data.graph_sigma_emb), dim=1))
        rotation = rotation / rot_norm * self.rot_final_layer(torch.cat((rot_norm, data.graph_sigma_emb), dim=1))

        if self.no_torsion or not data["ligand"].edge_mask.any():
            return translation, rotation, ligand.new_empty(0)

        bonds, edges, attributes, harmonics = self.build_bond_conv_graph(data)
        pos = data["ligand"].pos
        bond_axis = pos[bonds[1]] - pos[bonds[0]]
        bond_harmonics = o3.spherical_harmonics("2e", bond_axis, normalize=True, normalization="component")
        receiver, sender = edges
        harmonics = self.final_tp_tor(harmonics, bond_harmonics[receiver])
        endpoints = ligand[bonds[0], :self.ns] + ligand[bonds[1], :self.ns]
        attributes = torch.cat((attributes, ligand[sender, :self.ns], endpoints[receiver]), dim=1)
        torsion = self.tor_bond_conv(ligand, edges, attributes, harmonics, out_nodes=bonds.shape[1])
        return translation, rotation, self.tor_final_layer(torsion).squeeze(1)
