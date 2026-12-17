"""Explicit topology/graph mapping and the validated whole-molecule imaging."""
from pathlib import Path
import hashlib

import numpy as np
from rdkit import Chem
import openmm
from openmm import app, unit, Vec3


def digest(path):
    with Path(path).open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()


def index_array(data, n, label, ndim=1):
    array=np.asarray(data)
    if (array.ndim!=ndim or not array.size or array.dtype.kind not in 'iu' or
        array.min()<0 or array.max()>=n or np.unique(array).size!=array.size):
        raise ValueError(f'{label} must contain distinct zero-based OpenMM particle indices')
    return array


def read_state(path):
    path=Path(path)
    if path.suffix=='.npz':
        with np.load(path,allow_pickle=False) as data:
            return {k:data[k] for k in ('positions_nm','velocities_nm_ps','box_nm')}
    rst=app.AmberInpcrdFile(str(path),loadVelocities=True,loadBoxVectors=True)
    if rst.velocities is None or rst.boxVectors is None:
        raise ValueError('AMBER restart must contain positions, velocities and box vectors')
    return dict(positions_nm=np.asarray(rst.positions.value_in_unit(unit.nanometer)),
                velocities_nm_ps=np.asarray(rst.velocities.value_in_unit(unit.nanometer/unit.picosecond)),
                box_nm=np.asarray(rst.boxVectors.value_in_unit(unit.nanometer)))


def snapshot(ctx):
    state=ctx.getState(positions=True,velocities=True,enforcePeriodicBox=False)
    return dict(positions_nm=state.getPositions(asNumpy=True).value_in_unit(unit.nanometer),
                velocities_nm_ps=state.getVelocities(asNumpy=True).value_in_unit(unit.nanometer/unit.picosecond),
                box_nm=state.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer))


def restore(ctx,state):
    ctx.setPeriodicBoxVectors(*(Vec3(*v)*unit.nanometer for v in state['box_nm']))
    ctx.setPositions(state['positions_nm']*unit.nanometer)
    ctx.setVelocities(state['velocities_nm_ps']*unit.nanometer/unit.picosecond)


def positions(ctx):
    return ctx.getState(positions=True,enforcePeriodicBox=False).getPositions(asNumpy=True).value_in_unit(unit.nanometer)


def platform_for(settings):
    if settings.get('plugin_directory'):
        openmm.Platform.loadPluginsFromDirectory(str(settings['plugin_directory']))
    platform=openmm.Platform.getPlatformByName(settings['platform'])
    properties={}
    if platform.getName() in ('CUDA','OpenCL'):
        properties['Precision']='mixed'
        if settings.get('device_index') is not None:
            properties['DeviceIndex']=str(settings['device_index'])
    if platform.getName()=='CUDA':
        properties['DeterministicForces']='true'
    if platform.getName()=='CPU' and settings.get('threads') is not None:
        properties['Threads']=str(settings['threads'])
    return platform,properties


class AtomMap:
    def __init__(self, topology, mapping, ligand_sdf, topology_sha256):
        self.topology=topology
        if mapping.get('topology_sha256')!=topology_sha256:
            raise ValueError('Atom-map topology SHA-256 does not match the AMBER topology')
        atoms=list(topology.atoms())
        count=len(atoms)
        self.backbone=index_array(mapping['protein_backbone_indices'],count,'protein_backbone_indices')
        self.receptor=index_array(mapping['protein_indices'],count,'protein_indices',ndim=2)
        if self.receptor.shape[1]!=3:
            raise ValueError('protein_indices must be an (N, 3) array of N/CA/C particles')
        for triplet in self.receptor:
            mapped=[atoms[i] for i in triplet]
            if [a.name for a in mapped]!=['N','CA','C'] or len({a.residue for a in mapped})!=1:
                raise ValueError(f'Invalid receptor N/CA/C triplet: {triplet}')
        self.ligand=index_array(mapping['ligand_heavy_indices'],count,'ligand_heavy_indices')
        lig_all=index_array(mapping['ligand_all_indices'],count,'ligand_all_indices')
        chains=[index_array(a,count,'protein_chain_atom_indices') for a in mapping['protein_chain_atom_indices']]
        if not chains:
            raise ValueError('At least one protein group is required')
        self.protein=np.sort(np.concatenate(chains))
        if any(atoms[i].name!='CA' for i in self.backbone) or len(self.backbone)<24:
            raise ValueError('Frame construction requires at least 24 mapped protein C-alpha atoms')
        if not set(self.backbone).issubset(self.protein) or not set(self.receptor.ravel()).issubset(self.protein):
            raise ValueError('Mapped receptor and anchor atoms must belong to supplied protein groups')
        if not set(self.ligand).issubset(lig_all):
            raise ValueError('Ligand heavy atoms must belong to the supplied full ligand group')
        if {i for i in lig_all if atoms[i].element and atoms[i].element.atomic_number>1}!=set(self.ligand):
            raise ValueError('Full ligand group contains unmapped heavy atoms')
        self.groups=chains+[lig_all]+[index_array(a,count,'extra_groups') for a in mapping.get('extra_groups',[])]
        combined=np.concatenate(self.groups)
        if np.unique(combined).size!=combined.size:
            raise ValueError('Whole-molecule groups must be disjoint')
        self.keep=sorted(combined)
        mol=Chem.SDMolSupplier(str(ligand_sdf),removeHs=True,sanitize=True)[0]
        if mol is None or [a.GetAtomicNum() for a in mol.GetAtoms()]!=[
                atoms[i].element.atomic_number for i in self.ligand]:
            raise ValueError('SDF heavy-atom elements do not match the explicit topology atom map')
        idx={atom:i for i,atom in enumerate(self.ligand)}
        bonds=[(a.index,b.index) for a,b in topology.bonds()]
        model_edges={tuple(sorted((idx[a],idx[b]))) for a,b in bonds if a in idx and b in idx}
        if model_edges!={tuple(sorted((b.GetBeginAtomIdx(),b.GetEndAtomIdx()))) for b in mol.GetBonds()}:
            raise ValueError('SDF and mapped topology ligand bond connectivity differ')
        self.order_names=[atoms[i].name for i in self.ligand]
        adj={i:[] for i in self.keep}
        for a,b in bonds:
            if a in adj and b in adj:
                adj[a].append(b)
                adj[b].append(a)
        self.levels=[]
        for group in self.groups:
            allowed=set(group)
            seen={group[0]}
            current=[group[0]]
            while current:
                parents,children=[],[]
                for a in current:
                    for b in adj[a]:
                        if b in allowed and b not in seen:
                            parents.append(a)
                            children.append(b)
                            seen.add(b)
                if children:
                    self.levels.append((np.asarray(parents),np.asarray(children)))
                current=children
            if seen!=allowed:
                raise ValueError('Each protein, ligand or extra group must be one bonded molecule')
        self.chains=chains
        subset=app.Modeller(topology,np.zeros((count,3))*unit.nanometer)
        kept=set(self.keep)
        subset.delete([a for a in atoms if a.index not in kept])
        self.solute_topology=subset.topology

    def reconstruct(self, coords, box, parent=None):
        p=np.array(coords,dtype=float)
        if not np.isfinite(p[self.keep]).all() or abs(np.linalg.det(box))<1e-6:
            raise ValueError('Nonfinite solute coordinates or invalid box')
        inv=np.linalg.inv(box)
        for src,dest in self.levels:
            delta=(coords[dest]-coords[src])@inv
            p[dest]=p[src]+(delta-np.rint(delta))@box
        if parent is not None:
            for group in self.groups:
                frac=(p[group].mean(0)-parent[group].mean(0))@inv
                p[group]-=np.rint(frac)@box
        return p
