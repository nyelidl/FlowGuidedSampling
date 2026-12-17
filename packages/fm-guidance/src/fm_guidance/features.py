"""Static graph preparation with cached ESM-2 features and explicit atom IDs."""
from pathlib import Path
import hashlib

from Bio.PDB import PDBParser, Polypeptide
import numpy as np
from rdkit import Chem
import torch
from torch_geometric.data import HeteroData

from ._core.datasets.process_mols import (parse_pdb_from_path, extract_receptor_structure,
    get_rec_graph, get_lig_graph_with_matching, receptor_residues)


def ligand_molecule(path):
    mol=Chem.SDMolSupplier(str(path),sanitize=True,removeHs=False)[0]
    if mol is None or not mol.GetNumConformers():
        raise ValueError('Expected a sanitizable SDF with Cartesian coordinates')
    return mol


def topology(mol):
    return (tuple(a.GetAtomicNum() for a in mol.GetAtoms()),
            tuple(sorted((min(b.GetBeginAtomIdx(),b.GetEndAtomIdx()),
                max(b.GetBeginAtomIdx(),b.GetEndAtomIdx()),str(b.GetBondType()))
                for b in mol.GetBonds())))


class ESMFeatures:
    """Read sequence-keyed embeddings or derive them from a local ESM-2 checkpoint."""
    def __init__(self, cache=None, weights=None, device='cpu'):
        self.cache_directory=Path(cache) if cache is not None else None
        self.weights=Path(weights) if weights is not None else None
        self.device=device
        self.model=None
        self.memory={}

    def __call__(self, sequence):
        if not sequence:
            return torch.empty((0,1280))
        key=hashlib.sha256(sequence.encode()).hexdigest()
        if key in self.memory:
            return self.memory[key]
        path=self.cache_directory/f'{key}.pt' if self.cache_directory is not None else None
        if path is not None and path.is_file():
            output=torch.load(path,map_location='cpu',weights_only=True)
        else:
            if self.weights is None or not self.weights.is_file():
                raise FileNotFoundError(f'Provide cached ESM embeddings ({key}.pt) or a local ESM-2 checkpoint')
            if self.model is None:
                import esm
                model_data=torch.load(self.weights,map_location='cpu',weights_only=False)
                model,alphabet=esm.pretrained.load_model_and_alphabet_core('esm2_t33_650M_UR50D',model_data,None)
                self.model=model.to(self.device).eval()
                self.converter=alphabet.get_batch_converter(truncation_seq_length=1022)
            pieces=[]
            with torch.no_grad():
                for i in range(0,len(sequence),1022):
                    part=sequence[i:i+1022]
                    _,_,tokens=self.converter([(key,part)])
                    feat=self.model(tokens.to(self.device),repr_layers=[33],return_contacts=False)
                    pieces.append(feat['representations'][33][0,1:len(part)+1].cpu().half())
            output=torch.cat(pieces)
            if path is not None:
                path.parent.mkdir(parents=True,exist_ok=True)
                torch.save(output,path)
        if output.shape!=(len(sequence),1280) or not torch.isfinite(output).all():
            raise ValueError(f'Invalid ESM-2 layer-33 features for chain {key}')
        # Disk-backed runs can process thousands of sequences without retaining them all.
        result=output.float()
        if self.cache_directory is None:
            self.memory[key]=result
        return result


def build_graph(protein, ligand, embeddings, *, name='complex', matching=False):
    """Build a ForceFM graph. Protein mapping refers to ATOM records in the first model."""
    model=parse_pdb_from_path(str(protein))
    mol=ligand_molecule(ligand)
    heavy=Chem.RemoveHs(mol)
    if not 1<=heavy.GetNumAtoms()<=50:
        raise ValueError('Expected 1–50 ligand heavy atoms')
    sequence=[''.join(Polypeptide.protein_letters_3to1.get(res.resname,'X')
                      for res in receptor_residues(chain)) for chain in model]
    chain_features=[embeddings(seq) for seq in sequence] if callable(embeddings) else embeddings
    receptor,ca,n,c,lm=extract_receptor_structure(model,chain_features)
    graph=HeteroData(name=name)
    get_lig_graph_with_matching(mol,graph,matching=matching)
    get_rec_graph(receptor,ca,n,c,graph,lm_embeddings=lm)
    if graph['receptor'].x.shape[1]!=1281:
        raise ValueError('ForceFM requires a residue type and 1280 pretrained ESM-2 features')
    center=graph['receptor'].pos.mean(0,keepdim=True)
    graph['receptor'].pos-=center
    graph['ligand'].pos-=center
    graph.original_center=center
    return graph,heavy


def protein_mapping(protein, graph):
    """Map graph N/CA/C sites to the first-model ATOM line order via coordinate and atom name."""
    records=[]
    for ln in Path(protein).read_text().splitlines():
        if ln.startswith('ENDMDL'):
            break
        if ln.startswith('ATOM  '):
            records.append((ln[12:16].strip(),[float(ln[i:i+8]) for i in (30,38,46)]))
    ca=np.asarray(graph['receptor'].pos+graph.original_center)
    vec=np.asarray(graph['receptor'].side_chain_vecs)
    result=[]
    for name,coordinates in zip(('N','CA','C'),(ca+vec[:,0],ca,ca+vec[:,1])):
        indices=np.array([i for i,(a,_) in enumerate(records) if a==name],dtype=int)
        if not len(indices):
            raise ValueError(f'No {name} atoms in the first PDB model')
        from scipy.spatial import cKDTree
        d,k=cKDTree([records[i][1] for i in indices]).query(coordinates)
        if np.any(d>.025) or len(set(k))!=len(k):
            raise ValueError(f'Cannot uniquely map graph {name} coordinates. Supply explicit protein_indices.')
        result.append(indices[k])
    return np.stack(result,axis=1)
