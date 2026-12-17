import json
from pathlib import Path
import numpy as np
from rdkit import Chem
from scipy.ndimage import label, generate_binary_structure
from scipy.spatial import cKDTree
from ._chemical import pdb_atoms

RADII={"C":1.70,"N":1.55,"O":1.52,"F":1.47,"P":1.80,"S":1.80,"CL":1.75,"BR":1.85,"I":1.98}
PROBES=(1.0,1.5,2.0,2.5,3.0)

def unit_directions(n,seed):
    rng=np.random.default_rng(seed)
    v=rng.normal(size=(n,3));return v/np.linalg.norm(v,axis=1,keepdims=True)

def clearance_grid(protein_xyz,protein_r,center,spacing=0.5,halfwidth=20.0):
    axis=np.arange(-halfwidth,halfwidth+spacing/2,spacing)
    shape=(len(axis),)*3
    tree=cKDTree(protein_xyz)
    clearance=np.empty(np.prod(shape),np.float32)
    for lo in range(0,len(clearance),30000):
        hi=min(lo+30000,len(clearance));ix=np.arange(lo,hi)
        ijk=np.column_stack(np.unravel_index(ix,shape))
        pts=center+axis[ijk]
        d,ind=tree.query(pts,k=min(16,len(protein_xyz)))
        if d.ndim==1:d=d[:,None];ind=ind[:,None]
        clearance[lo:hi]=np.min(d-protein_r[ind],axis=1)
    return clearance.reshape(shape),axis

def grid_stats(clearance,center_index,spacing):
    out={}
    struct=generate_binary_structure(3,1)
    for probe in PROBES:
        free=clearance>=probe
        labs,nlab=label(free,structure=struct)
        target=int(labs[center_index])
        boundary=np.concatenate((labs[0].ravel(),labs[-1].ravel(),labs[:,0].ravel(),labs[:,-1].ravel(),labs[:,:,0].ravel(),labs[:,:,-1].ravel()))
        exterior=set(int(x) for x in np.unique(boundary) if x)
        out[str(probe)]={"center_to_exterior":bool(target and target in exterior),
                         "accessible_volume_A3":round(float(np.isin(labs,list(exterior)).sum()*spacing**3),2)}
    max_probe=max((p for p in PROBES if out[str(p)]["center_to_exterior"]),default=0.0)
    return out,max_probe

def pose_clearance(xyz,lig_r,tree,prot_r):
    d,ind=tree.query(xyz,k=min(16,len(prot_r)))
    if d.ndim==1:d=d[:,None];ind=ind[:,None]
    return float(np.min(d-0.75*(lig_r[:,None]+prot_r[ind])))

def rigid_exit(lig,lig_r,protein,prot_r,seed,attempts=256,step=0.25,max_distance=30.0):
    tree=cKDTree(protein);ctr=lig.mean(0)
    dirs=unit_directions(attempts,seed)
    if pose_clearance(lig,lig_r,tree,prot_r)<0:
        return None,"native_hard_sphere_overlap"
    offsets=np.arange(0,max_distance+step/2,step)
    for i,direction in enumerate(dirs):
        path=[];ok=True
        for offset in offsets:
            xyz=lig+offset*direction
            if pose_clearance(xyz,lig_r,tree,prot_r)<0:
                ok=False;break
            path.append([float(x) for x in xyz.mean(0)])
            if offset>=10 and float(tree.query(xyz)[0].min())>8:
                return {"direction":direction.tolist(),"path_centroids_A":path,
                        "length_A":float(offset),"proposal_index":i,"frames_checked":len(path)},"verified_straight_exit"
        if ok and offset>=max_distance:
            return {"direction":direction.tolist(),"path_centroids_A":path,
                    "length_A":float(offset),"proposal_index":i,"frames_checked":len(path)},"verified_straight_exit"
    return None,"no_verified_straight_exit_within_budget"

def evaluate(row,spacing,attempts,output):
    ident=row['id'];base=Path(row['source_dir'])
    ligfile=base/f'{ident}_ligand_refined.sdf';protfile=base/f'{ident}_protein.pdb'
    mol=Chem.SDMolSupplier(str(ligfile),removeHs=True,sanitize=True)[0]
    lig=np.asarray(mol.GetConformer().GetPositions(),float)
    lig_r=np.asarray([RADII.get(a.GetSymbol().upper(),1.8) for a in mol.GetAtoms()])
    atoms=[a for a in pdb_atoms(protfile) if a[0]=='ATOM']
    protein=np.asarray([a[3] for a in atoms]);prot_r=np.asarray([RADII.get(a[2],1.8) for a in atoms])
    ctr=lig.mean(0)
    near=np.linalg.norm(protein-ctr,axis=1)<45
    protein,prot_r=protein[near],prot_r[near]
    grid,axis=clearance_grid(protein,prot_r,ctr,spacing)
    stats,bottleneck=grid_stats(grid,(len(axis)//2,)*3,spacing)
    seed=sum((i+1)*ord(c) for i,c in enumerate(ident))+42
    path,reason=rigid_exit(lig,lig_r,protein,prot_r,seed,attempts)
    status='OPEN' if path is not None else 'UNCERTAIN'
    result={'id':ident,'status':status,'reason':reason,'grid_spacing_A':spacing,
            'max_connected_probe_A':bottleneck,'grid_stats':stats,
            'exit_path_length_A':path['length_A'] if path else None,'attempts':attempts,
            'native_hard_sphere_clearance_A':pose_clearance(lig,lig_r,cKDTree(protein),prot_r)}
    if path:
        dest=Path(output);dest.mkdir(parents=True,exist_ok=True)
        (dest/f'{ident}.json').write_text(json.dumps(path,indent=2)+'\n')
    return result

