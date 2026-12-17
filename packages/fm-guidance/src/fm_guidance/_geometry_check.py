import numpy as np
from rdkit import Chem
def geometry_check(x,reference,mol):
    bond_error=max((abs(np.linalg.norm(x[b.GetBeginAtomIdx()]-x[b.GetEndAtomIdx()])-
                        np.linalg.norm(reference[b.GetBeginAtomIdx()]-reference[b.GetEndAtomIdx()]))
                    for b in mol.GetBonds()),default=0.0)
    stereo_ok=True;stereo_checked=0
    for atom in mol.GetAtoms():
        if atom.GetChiralTag()==Chem.ChiralType.CHI_UNSPECIFIED:continue
        neighbors=[n.GetIdx() for n in atom.GetNeighbors()]
        if len(neighbors) not in (3,4):continue
        center=atom.GetIdx()
        def sign(coords):
            v=[coords[n]-coords[center] for n in neighbors]
            if len(v)==4:v=[v[0]-v[3],v[1]-v[3],v[2]-v[3]]
            return float(np.linalg.det(np.stack(v[:3])))
        a,b=sign(reference),sign(x)
        if abs(a)>1e-4 and abs(b)>1e-4:
            stereo_checked+=1
            if a*b<0:stereo_ok=False
    return {'max_bond_length_change_A':float(bond_error),
            'stereocenters_checked':stereo_checked,'stereochemistry_preserved':int(stereo_ok),
            'geometry_valid':int(bond_error<0.1 and stereo_ok)}
