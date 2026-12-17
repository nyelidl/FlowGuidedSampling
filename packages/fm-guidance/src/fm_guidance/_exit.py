from pathlib import Path
import numpy as np
from rdkit import Chem
from scipy.spatial import cKDTree
from ._accessibility import RADII, pdb_atoms

def exact_clearance(xyz,lig_r,tree,prot_r):
    near=tree.query_ball_point(xyz,r=4.1)
    best=float('inf')
    for i,indices in enumerate(near):
        if not indices:continue
        d=np.linalg.norm(tree.data[indices]-xyz[i],axis=1)
        best=min(best,float(np.min(d-0.75*(lig_r[i]+prot_r[indices]))))
    return best

def verify(row,path):
    ident=row['id'];base=Path(row['source_dir'])
    mol=Chem.SDMolSupplier(str(base/f'{ident}_ligand_refined.sdf'),removeHs=True,sanitize=True)[0]
    xyz=np.asarray(mol.GetConformer().GetPositions(),float)
    lr=np.asarray([RADII.get(a.GetSymbol().upper(),1.8) for a in mol.GetAtoms()])
    atoms=[a for a in pdb_atoms(base/f'{ident}_protein.pdb') if a[0]=='ATOM']
    prot=np.asarray([a[3] for a in atoms]);pr=np.asarray([RADII.get(a[2],1.8) for a in atoms])
    tree=cKDTree(prot)
    direction=np.asarray(path['direction'],float);length=float(path['length_A'])
    offsets=np.linspace(0,length,int(np.ceil(length/0.1))+1)
    min_clear=min(exact_clearance(xyz+d*direction,lr,tree,pr) for d in offsets)
    # Discrete margin of half the maximum interval follows from 1-Lipschitz continuity.
    margin=float(np.diff(offsets).max()/2) if len(offsets)>1 else 0.0
    return min_clear,margin,min_clear>margin
