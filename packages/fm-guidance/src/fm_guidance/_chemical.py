import numpy as np
from pathlib import Path
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
from rdkit.Chem.Scaffolds import MurckoScaffold
from scipy.spatial import cKDTree

METALS = {"ZN", "MG", "MN", "FE", "CO", "NI", "CU", "CD", "CA"}
WATERS = {"HOH", "WAT", "DOD"}

def pdb_atoms(path):
    atoms = []
    with path.open(errors="replace") as f:
        for line in f:
            if line[:6].strip() not in {"ATOM", "HETATM"} or line[16] not in {" ", "A"}:
                continue
            elem = line[76:78].strip().upper() or line[12:16].strip()[0].upper()
            if elem in {"H", "D"}:
                continue
            try:
                xyz = [float(line[i:i+8]) for i in (30,38,46)]
            except ValueError:
                continue
            atoms.append((line[:6].strip(), line[17:20].strip(), elem, np.asarray(xyz)))
    return atoms

def classify(row, raw_root):
    pdbid = row["PDBID"].lower()
    ident = "_".join((pdbid, row["Ligand Name"], row["Ligand Chain"], row["Ligand Residue Number"]))
    base = Path(raw_root) / pdbid / ident
    names = {k: base / f"{ident}_{suffix}" for k,suffix in {
        "ligand": "ligand_refined.sdf", "protein": "protein.pdb", "protein_refined": "protein_refined.pdb",
        "hetero": "hetatm.pdb", "ligand_original": "ligand.pdb"}.items()}
    result = {"id":ident,"pdbid":pdbid,"source_dir":str(base),"resolution":row["Resolution"],
              "uniprot":row["Protein UniProtID"],"status":"INVALID","reasons":"","heavy_atoms":"",
              "rotatable_bonds":"","scaffold":"","min_protein_ligand_A":"","nearby_hetero":""}
    reasons, uncertain = [], []
    try:
        resolution = float(row["Resolution"])
        if resolution > 2.5: reasons.append("resolution_above_2.5A")
    except ValueError:
        reasons.append("non_numeric_or_missing_resolution")
    missing = [k for k,p in names.items() if not p.is_file()]
    if missing:
        reasons.append("missing_structure:"+",".join(missing))
        result["reasons"]=";".join(reasons)
        return result
    try:
        mol = Chem.SDMolSupplier(str(names["ligand"]), removeHs=False, sanitize=True)[0]
        if mol is None or not mol.GetNumConformers():
            raise ValueError("unreadable_or_unsanitizable_sdf")
        heavy = Chem.RemoveHs(mol)
        n = heavy.GetNumHeavyAtoms()
        rot = rdMolDescriptors.CalcNumRotatableBonds(heavy)
        result["heavy_atoms"],result["rotatable_bonds"]=n,rot
        result["scaffold"]=MurckoScaffold.MurckoScaffoldSmiles(mol=heavy)
        if n<10 or n>50: reasons.append("heavy_atom_count_outside_10_50")
        if rot>10: reasons.append("more_than_10_rotatable_bonds")
        if any(a.GetAtomicNum() not in {6,7,8,9,15,16,17,35,53} for a in heavy.GetAtoms()):
            reasons.append("unsupported_ligand_element")
        if any(a.HasProp("_CIPCode") for a in heavy.GetAtoms()):
            Chem.AssignStereochemistry(heavy, cleanIt=True, force=True)
        lig = np.asarray(heavy.GetConformer().GetPositions(),float)
        lig_tree = cKDTree(lig)
        original = pdb_atoms(names["protein"])
        prot = np.asarray([a[3] for a in original if a[0]=="ATOM"],float)
        if not len(prot): reasons.append("empty_protein")
        else:
            mind = float(cKDTree(prot).query(lig)[0].min())
            result["min_protein_ligand_A"]=f"{mind:.3f}"
            if mind<1.5: reasons.append("severe_native_clash_below_1.5A")
            elif mind<1.8: uncertain.append("possible_covalent_or_close_contact")
        het = pdb_atoms(names["hetero"])
        near = [(a[1],a[2],float(lig_tree.query(a[3])[0])) for a in het if a[0]=="HETATM" and a[1] not in WATERS]
        result["nearby_hetero"] = ",".join(sorted({f"{res}:{el}" for res,el,d in near if d<6}))
        if any(el in METALS and d<5 for _,el,d in near): reasons.append("metal_within_5A")
        if any(el not in METALS and d<6 for _,el,d in near): uncertain.append("nearby_nonwater_component")
        # Refined heavy atoms absent in original near ligand flag an incomplete experimental pocket.
        refined = pdb_atoms(names["protein_refined"])
        # Coordinate refinement moves atoms, so compare heavy counts near ligand instead of exact coordinates.
        if len(refined)>0 and len(original)>0:
            orig_coords=np.asarray([a[3] for a in original if a[0]=="ATOM"])
            ref_coords=np.asarray([a[3] for a in refined if a[0]=="ATOM"])
            orig_near=int(np.sum(lig_tree.query(orig_coords)[0]<6)) if len(orig_coords) else 0
            ref_near=int(np.sum(lig_tree.query(ref_coords)[0]<6)) if len(ref_coords) else 0
            if ref_near>orig_near+2: uncertain.append("refined_pocket_has_added_heavy_atoms")
    except Exception as exc:
        reasons.append("structure_parse_error:"+type(exc).__name__)
    result["status"]="INVALID" if reasons else "UNCERTAIN" if uncertain else "CHEMICAL_PASS_PENDING_ACCESSIBILITY"
    result["reasons"]=";".join(reasons+uncertain)
    return result
