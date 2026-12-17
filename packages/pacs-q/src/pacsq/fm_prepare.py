"""Adapt full-system coordinates to the public FM-Guidance preparation interface."""
from importlib.metadata import version
import hashlib
import json
import os
from pathlib import Path
import tempfile
from collections import defaultdict

import numpy as np

from .geometry import checked_indices
from .io import atomic_write, digest, lock, read_json, write_json

AMINO = dict(zip(
    "ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR".split(),
    "ACDEFGHIKLMNPQRSTVWY"))
ALIASES = {"CYX":"CYS", "CYM":"CYS", "HID":"HIS", "HIE":"HIS", "HIP":"HIS", "HSD":"HIS",
           "HSE":"HIS", "HSP":"HIS", "ASH":"ASP", "GLH":"GLU", "LYN":"LYS"}
FEATURES = {"esm": "esm2_t33_650M_UR50D", "layer": 33, "width": 1280,
            "receptor": "complete selected N/CA/C residues in peptide-chain order", "format": 2}
PDB_CHAIN_IDS = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789"


def infer_weights(checkpoint):
    import torch
    try:
        record = torch.load(checkpoint, map_location="meta", mmap=True, weights_only=False)
    except (RuntimeError, ValueError) as exc:
        raise ValueError("Cannot read checkpoint metadata. Specify explicit FM weights: ema or raw") from exc
    if not isinstance(record, dict):
        raise ValueError("Unsupported checkpoint metadata. Specify explicit FM weights: ema or raw")
    adapted = record.get("run")
    pretraining = record.get("run_config")
    if isinstance(adapted, dict) and adapted.get("method") in ("FT-M2", "Scratch-M2") and not pretraining:
        return "raw"
    if isinstance(pretraining, dict) and pretraining.get("effective_manifest_sha256") and (
            isinstance(record.get("epoch"), int) and not adapted):
        return "ema"
    raise ValueError("Ambiguous checkpoint metadata. Specify explicit FM weights: ema or raw")


def _protein(system, selected):
    atoms = system.structure.atoms
    residues = defaultdict(list)
    for atom in map(int, selected):
        residues[atoms[atom].residue.idx].append(atom)
    selection = set(selected)
    entries = {}
    for residue_id, ids in sorted(residues.items()):
        residue = system.structure.residues[residue_id]
        name = ALIASES.get(residue.name, residue.name)
        if name not in AMINO:
            raise ValueError(f"Unsupported FM protein residue {residue_id+1} {residue.name}; correct protein_selection")
        if len(ids) != len(residue.atoms):
            raise ValueError(f"FM protein_selection must include complete residues, including {residue_id+1}")
        ordered = {atoms[i].name:i for i in ids}
        if any(sum(atoms[i].name == atom for i in ids) != 1 for atom in ("N","CA","C")):
            raise ValueError(f"Incomplete or ambiguous N/CA/C backbone for residue {residue_id+1}")
        if len({system.root_for_atom[i] for i in ids}) != 1:
            raise ValueError(f"Protein residue {residue_id+1} does not belong to one bonded molecule")
        entries[residue_id] = (residue, name, ids, [ordered[a] for a in ("N","CA","C")])
    # Infer sequence chains from directed peptide connectivity. Covalent
    # disulfides can join two distinct chains in an unlabeled AMBER topology.
    next_residue, previous = {}, set()
    for a,b in system.bonds:
        if {atoms[a].name,atoms[b].name} != {"C","N"}:
            continue
        c,n = (a,b) if atoms[a].name == "C" else (b,a)
        i,j = atoms[c].residue.idx,atoms[n].residue.idx
        if i == j:
            continue
        if (c in selection) != (n in selection):
            raise ValueError(f"FM selection cuts a peptide bond at residues {i+1}, {j+1}; "
                             "supply complete chains or advanced explicit mapping")
        if c in selection:
            if i in next_residue or j in previous or (atoms[c].residue.chain and
                    atoms[n].residue.chain and atoms[c].residue.chain!=atoms[n].residue.chain):
                raise ValueError("Ambiguous or branched protein sequence; supply an advanced explicit mapping")
            next_residue[i]=j
            previous.add(j)
    chains, covered = [], set()
    for start in sorted(set(entries)-previous):
        chain=[]
        current=start
        while current is not None:
            if current in covered:
                raise ValueError("Protein chain traversed twice; supply an advanced explicit mapping")
            covered.add(current)
            chain.append(entries[current])
            current=next_residue.get(current)
        chains.append(chain)
    if covered!=set(entries):
        raise ValueError("Cyclic protein sequence requires an advanced explicit mapping")
    if len(chains) > len(PDB_CHAIN_IDS):
        raise ValueError("Too many disconnected receptor chains for automatic FM PDB export")
    return chains



def _ligand_molecule(path):
    from rdkit import Chem
    supplier = Chem.SDMolSupplier(path, removeHs=True)
    if len(supplier) != 1 or supplier[0] is None:
        raise ValueError("FM ligand SDF must contain exactly one sanitizable chemical structure")
    return supplier[0]


def _ligand_map(system, ligand, mol, coordinates):
    """Exact element/connectivity isomorphism, then 3D stereochemistry and symmetry."""
    import networkx as nx
    from rdkit import Chem
    atoms = system.structure.atoms
    ligand = checked_indices(ligand, system.n)
    atom_set = set(ligand)
    ligand_heavy = sorted(int(i) for i in atom_set if atoms[i].atomic_number != 1)
    if len(ligand_heavy) != mol.GetNumAtoms() or any(atoms[i].atomic_number < 1 for i in ligand):
        raise ValueError("Ligand selection and SDF disagree in heavy-atom count or element assignments")
    if len({atoms[i].residue.idx for i in ligand}) != 1 or set(a.idx for a in atoms[ligand[0]].residue.atoms) != atom_set:
        raise ValueError("Automatic FM mapping requires one complete ligand residue; use an explicit map otherwise")
    topology = nx.Graph()
    topology.add_nodes_from((i, {"element":atoms[i].atomic_number}) for i in ligand_heavy)
    size = set(ligand_heavy)
    for a,b in system.bonds:
        if (a in atom_set) != (b in atom_set):
            raise ValueError("Automatic FM mapping does not support a covalently attached or incomplete ligand")
        if a in size and b in size:
            topology.add_edge(a,b)
    chemical = nx.Graph()
    chemical.add_nodes_from((a.GetIdx(), {"element":a.GetAtomicNum()}) for a in mol.GetAtoms())
    chemical.add_edges_from((b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds())
    if not nx.is_connected(topology) or not nx.is_connected(chemical):
        raise ValueError("FM ligand must be one connected molecule")
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    atom_stereo = {a.GetIdx():a.GetProp("_CIPCode") for a in mol.GetAtoms() if a.HasProp("_CIPCode")}
    bond_stereo = {b.GetIdx():b.GetStereo() for b in mol.GetBonds()
                   if b.GetStereo() not in (Chem.BondStereo.STEREONONE, Chem.BondStereo.STEREOANY)}
    ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False, includeChirality=True))
    matcher = nx.algorithms.isomorphism.GraphMatcher(chemical, topology,
                                node_match=lambda a,b:a["element"]==b["element"])
    accepted = []
    for n,mapping in enumerate(matcher.isomorphisms_iter(), 1):
        if n > 10000:
            raise ValueError("Too many ligand graph isomorphisms; supply an explicit FM mapping")
        order = tuple(int(mapping[i]) for i in range(mol.GetNumAtoms()))
        if atom_stereo or bond_stereo:
            copy = Chem.Mol(mol)
            copy.RemoveAllConformers()
            conf = Chem.Conformer(len(order))
            for i,j in enumerate(order):
                conf.SetAtomPosition(i, tuple(coordinates[j]))
            copy.AddConformer(conf)
            Chem.RemoveStereochemistry(copy)
            Chem.AssignStereochemistryFrom3D(copy)
            if any(not copy.GetAtomWithIdx(i).HasProp("_CIPCode") or
                   copy.GetAtomWithIdx(i).GetProp("_CIPCode") != tag for i,tag in atom_stereo.items()):
                continue
            category = {Chem.BondStereo.STEREOE:1,Chem.BondStereo.STEREOTRANS:1,
                        Chem.BondStereo.STEREOZ:-1,Chem.BondStereo.STEREOCIS:-1}
            if any(category.get(copy.GetBondWithIdx(i).GetStereo()) != category.get(tag)
                   for i,tag in bond_stereo.items()):
                continue
        accepted.append(order)
    if not accepted:
        raise ValueError("No element/connectivity/stereochemistry-preserving FM ligand map; verify SDF and topology")
    first = accepted[0]
    rank_by_particle = dict(zip(first, ranks))
    if any(any(rank_by_particle[j] != ranks[i] for i,j in enumerate(order)) for order in accepted):
        raise ValueError("Ambiguous ligand mapping between chemically distinct atoms; supply an explicit FM atom map")
    return min(accepted), len(accepted)


def _protein_text(system, chains, x):
    records = []
    serial = 0
    for chain, cid in zip(chains, PDB_CHAIN_IDS):
        for rid, (_, resname, ids, _) in enumerate(chain, 1):
            if rid > 9999:
                raise ValueError("Automatic protein PDB exceeds supported residue numbering")
            for index in ids:
                a = system.structure.atoms[index]
                if (serial >= 99999 or len(a.name)>4 or max(abs(x[index]))>=999.99):
                    raise ValueError("Automatic protein export exceeds PDB field limits")
                serial += 1
                px,py,pz = x[index]
                from parmed.periodic_table import Element
                element = Element[a.atomic_number]
                records.append(f"ATOM  {serial:5d} {a.name:>4s} {resname} {cid}{rid:4d}    "
                               f"{px:8.3f}{py:8.3f}{pz:8.3f}{1.:6.2f}{0.:6.2f}          {element:>2s}")
        records.append("TER")
    return "\n".join(records + ["END"]) + "\n"


def resources(cfg):
    default = Path(os.environ.get("XDG_CACHE_HOME", Path.home()/".cache"))/"pacsq"/"esm2_t33_650M_UR50D"
    cache = Path(cfg.get("esm_cache") or os.environ.get("PACSQ_ESM_CACHE", default)).expanduser().resolve()
    location = cfg.get("esm_weights") or os.environ.get("PACSQ_ESM_WEIGHTS")
    weights = Path(location).expanduser().resolve() if location else None
    if weights is not None and not weights.is_file():
        raise ValueError(f"Local ESM weights do not exist: {weights}")
    return cache, weights


def automatic(system, cfg, model):
    """Build or reopen a locally generated, versioned PreparedSystem."""
    from fm_guidance import PreparedSystem
    import torch
    if not hasattr(system,"initial") or not hasattr(system,"fm_cache"):
        raise ValueError("Automatic FM preparation requires an initial state and a run cache directory")
    source = system.initial
    chains = _protein(system, system.select(cfg["protein_selection"]))
    seqs = ["".join(AMINO[name] for _,name,_,_ in chain) for chain in chains]
    seq_hashes = [hashlib.sha256(seq.encode()).hexdigest() for seq in seqs]
    embedding_cache, esm_weights = resources(cfg)
    direct_embeddings = cfg.get("embeddings")
    material = {"topology_sha256":digest(system.path), "ligand_sha256":digest(cfg["ligand"]),
                "initial_sha256":digest(system.initial_path), "fm_guidance_version":version("FM-Guidance"),
                "selections": {k:cfg[k] for k in ("protein_selection","ligand_selection")},
                "features": FEATURES, "esmdir":str(embedding_cache), "sequences":seqs,
                "esm_weights": [str(esm_weights), esm_weights.stat().st_size,
                                esm_weights.stat().st_mtime_ns] if esm_weights else None,
                "precomputed_embeddings_sha256":digest(direct_embeddings) if direct_embeddings else None,
                "explicit_map_sha256":digest(cfg["mapping"]) if cfg.get("mapping") else None}
    key = hashlib.sha256(json.dumps(material,sort_keys=True).encode()).hexdigest()[:24]
    directory = system.fm_cache/key
    directory.mkdir(parents=True, exist_ok=True)
    metadata = directory/"metadata.json"
    path_map, prepared_file, path_pdb = (directory/x for x in ("atom_map.json","prepared.pt","protein.pdb"))
    def embed_hashes():
        return {k:digest(embedding_cache/f"{k}.pt") if (embedding_cache/f"{k}.pt").is_file() else None
                for k in sorted(set(seq_hashes))} if not direct_embeddings else {}
    with lock(directory):
        if metadata.is_file():
            record = read_json(metadata)
            if (record["inputs"] == material and record["sequence_embedding_hashes"] == embed_hashes()
                    and all(path.is_file() and digest(path)==record["artifacts"][path.name]
                            for path in (path_map, prepared_file, path_pdb))):
                prepared = torch.load(prepared_file, map_location="cpu", weights_only=False)
                if isinstance(prepared, PreparedSystem):
                    return read_json(path_map), prepared, metadata, True
        ligand = system.select(cfg["ligand_selection"])
        groups = [[i for _,_,ids,_ in chain for i in ids] for chain in chains]
        protein = [triplet for chain in chains for _,_,_,triplet in chain]
        if len(protein) < 3:
            raise ValueError("FM requires at least three mapped backbone residues")
        xyz = system.whole(source.x, source.box)
        if cfg.get("mapping"):
            m=read_json(Path(cfg["mapping"]))
            if (m["protein_indices"] != protein or set(m["ligand_all_indices"])!=set(ligand)):
                raise ValueError("Explicit map and automatic selections disagree; supply matching selections or prepared graph")
        else:
            heavy, symmetry_count = _ligand_map(system, ligand, _ligand_molecule(cfg["ligand"]), xyz)
            m = dict(topology_sha256=material["topology_sha256"],protein_indices=protein,
                     protein_backbone_indices=[p[1] for p in protein],protein_chain_atom_indices=groups,
                     ligand_heavy_indices=list(heavy),ligand_all_indices=ligand.tolist(),
                     symmetry_equivalent_mapping_count=symmetry_count,
                     protein_residues=[[dict(topology_residue_index=int(r.idx),topology_residue_number=int(r.number),
                                             chain=r.chain,original_name=r.name,model_name=name)
                                        for r,name,_,_ in chain] for chain in chains])
        atomic_write(path_pdb, _protein_text(system, chains, xyz))
        write_json(path_map,m)
        kwargs = dict(protein=str(path_pdb),ligand=cfg["ligand"],protein_indices=m["protein_indices"],
                      ligand_indices=m["ligand_heavy_indices"])
        if direct_embeddings:
            e=torch.load(direct_embeddings,map_location="cpu",weights_only=True)
            kwargs["embeddings"]=[e] if torch.is_tensor(e) else e
            if not isinstance(kwargs["embeddings"],(tuple,list)) or len(kwargs["embeddings"])!=len(seqs):
                raise ValueError("Precomputed embeddings must be a tensor for one chain or a tensor list in chain order")
            for index, (seq, e) in enumerate(zip(seqs,kwargs["embeddings"])):
                if not torch.is_tensor(e) or tuple(e.shape)!=(len(seq),1280) or not torch.isfinite(e).all():
                    raise ValueError(f"Invalid precomputed ESM embedding shape or values for chain {index+1}")
        else:
            embedding_cache.mkdir(parents=True,exist_ok=True)
            kwargs.update(esm_cache=str(embedding_cache),esm_weights=str(esm_weights) if esm_weights else None)
        if direct_embeddings or all((embedding_cache/f"{k}.pt").is_file() for k in seq_hashes):
            prepared=model.prepare_system(**kwargs)
        else:
            with lock(embedding_cache):
                prepared=model.prepare_system(**kwargs)
        with tempfile.NamedTemporaryFile(dir=directory,delete=False) as stream:
            temp=Path(stream.name)
            torch.save(prepared,stream)
        temp.replace(prepared_file)
        write_json(metadata, {"inputs":material,"sequence_embedding_hashes":embed_hashes(),
                   "artifacts":{p.name:digest(p) for p in (path_map,prepared_file,path_pdb)},
                   "mapping":m,"torsion_edges":prepared.torsion_edges.tolist(),
                   "checkpoint_compatibility":"FM-Guidance 0.1 M2-Large/TA-M2 architecture; weights load independently"})
        return m, prepared, metadata, False
