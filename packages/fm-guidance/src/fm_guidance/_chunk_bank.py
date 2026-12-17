"""Replay accepted 20-epoch pose chunks without native-coordinate input."""
from __future__ import annotations

import copy
import csv
import hashlib
import json
import time
from pathlib import Path

import numpy as np
import torch




def digest(path):
    block=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for part in iter(lambda:stream.read(1024*1024),b''):
            block.update(part)
    return block.hexdigest()


class ChunkBank:
    def __init__(self, manifest, graphs, poses):
        self.graph_directory=Path(graphs)
        self.pose_directory=Path(poses)
        self.manifest=Path(manifest)
        self.rows=list(csv.DictReader(self.manifest.open()))
        self.ids=[row['id'] for row in self.rows]
        if len(self.ids)!=len(set(self.ids)):
            raise ValueError('Duplicate effective training complexes')
        self.graphs={}
        self.arrays={}
        self.block=None

    def load_graphs(self):
        for index,ident in enumerate(self.ids,1):
            graph=torch.load(self.graph_directory/f'heterograph_{ident}.pt',
                             map_location='cpu',weights_only=False)
            if 'orig_pos' in graph['ligand']:
                del graph['ligand'].orig_pos
            if 'rmsd_matching' in graph:
                del graph.rmsd_matching
            self.graphs[ident]=graph
            if index%250==0:print('loaded graphs',index,'/',len(self.ids),flush=True)

    def load_block(self,block,wait=False):
        folder=self.pose_directory/f'block_{block:02d}'
        marker=folder/'manifest.json'
        while not marker.exists():
            if not wait:
                raise FileNotFoundError(marker)
            print('waiting for accepted pose block',block,flush=True)
            time.sleep(20)
        record=json.loads(marker.read_text())
        if record['manifest_sha256']!=digest(self.manifest):
            raise ValueError(f'Pose block {block} was built for a different complex manifest')
        if record['complete_systems']!=len(self.ids) or record['failed_systems']:
            raise ValueError(f'Incomplete accepted pose block {block}')
        arrays={}
        for ident in self.ids:
            with np.load(folder/f'{ident}.npz') as source:
                arrays[ident]={key:source[key] for key in source.files}
            if len(arrays[ident]['time'])!=20:
                raise ValueError(f'Incomplete sample count: {ident} block {block}')
        self.arrays=arrays;self.block=block
        print('loaded pose block',block,'systems',len(arrays),flush=True)

    def sample(self,ident,epoch):
        block=epoch//20
        if self.block!=block:
            raise ValueError(f'Wrong loaded block {self.block} for epoch {epoch}')
        slot=epoch%20
        graph=copy.deepcopy(self.graphs[ident]);arr=self.arrays[ident]
        graph['ligand'].pos=torch.from_numpy(arr['positions_A'][slot].copy())
        graph.u_tr=torch.from_numpy(arr['u_tr'][slot].copy()).reshape(1,3)
        graph.u_rot=torch.from_numpy(arr['u_rot'][slot].copy()).reshape(1,3)
        graph.u_tor=torch.from_numpy(arr['u_tor'][slot].copy())
        graph.num_torsions=torch.tensor([len(graph.u_tor)],dtype=torch.long)
        edges=graph['ligand','ligand'].edge_index.T[graph['ligand'].edge_mask]
        masks=graph['ligand'].mask_rotate if isinstance(graph['ligand'].mask_rotate,np.ndarray) \
            else graph['ligand'].mask_rotate[0]
        return (graph,float(arr['time'][slot]),edges,masks,
                arr['u_atomic'][slot],str(arr['category'][slot]),
                str(arr['sample_type'][slot]))
