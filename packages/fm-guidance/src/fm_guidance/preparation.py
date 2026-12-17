"""Build graph and accepted-perturbation caches from caller-supplied structures."""
import csv
import hashlib
import json
from pathlib import Path
import random

import numpy as np
from rdkit import rdBase
import torch

from ._accessibility import evaluate
from ._chemical import classify
from ._exit import verify
from ._prior import AccessibleMultiScalePrior
from ._pretraining_poses import one
from ._chunk_bank import digest
from .features import ESMFeatures, build_graph


def read_rows(path):
    path=Path(path).resolve()
    with path.open() as f:
        rows=list(csv.DictReader(f))
    if not rows or len({r['id'] for r in rows})!=len(rows):
        raise ValueError('Expected nonempty manifest with unique id and source_dir')
    for r in rows:
        if not r['id'] or Path(r['id']).name!=r['id'] or r['id'] in ('.','..'):
            raise ValueError('Each id must be one filename component')
        r['source_dir']=str((path.parent/r['source_dir']).resolve())
    return rows


def seed_all(seed):
    random.seed(seed)
    np.random.seed(seed % (2**32))
    torch.manual_seed(seed)
    rdBase.SeedRandomNumberGenerator(seed % (2**32))


def graph_path(graphs, ident):
    return Path(graphs)/f'heterograph_{ident}.pt'


def qualify(row, paths, verified_paths=None):
    ident=row['id']
    root=Path(row['source_dir']).parent.parent
    if verified_paths:
        path=json.loads((Path(verified_paths)/f'{ident}.json').read_text())
        result={'id':ident,'status':'OPEN','path_origin':'supplied'}
    else:
        pieces=ident.split('_')
        if len(pieces)!=4 or Path(row['source_dir']).name!=ident or 'resolution' not in row:
            raise ValueError('New QC needs HiQBind id, resolution, and <raw>/<pdbid>/<id> source_dir')
        q=classify(dict(zip(('PDBID','Ligand Name','Ligand Chain','Ligand Residue Number'),pieces),
                        Resolution=row['resolution'],**{'Protein UniProtID':row.get('uniprot','')}),root)
        if q['status']!='CHEMICAL_PASS_PENDING_ACCESSIBILITY':
            raise ValueError(f'{ident} chemical screen: {q["status"]}: {q["reasons"]}')
        result=evaluate(row,.5,256,paths)
        if result['status']!='OPEN':
            raise ValueError(f'{ident} accessibility screen: {result["reason"]}')
        path=json.loads((paths/f'{ident}.json').read_text())
    clearance,margin,verified=verify(row,path)
    if not verified:
        raise ValueError(f'{ident} failed exact rigid exit verification at {clearance:g} Å clearance')
    paths.mkdir(parents=True,exist_ok=True)
    (paths/f'{ident}.json').write_text(json.dumps(path,indent=2)+'\n')
    return dict(result,exact_min_clearance_A=clearance,required_margin_A=margin)


def prepare(settings):
    manifest=Path(settings['manifest'])
    rows=read_rows(manifest)
    out=Path(settings['work_dir'])
    out.mkdir(parents=True,exist_ok=True)
    graphs,paths,poses=(out/x for x in ('graphs','paths','poses'))
    graphs.mkdir(exist_ok=True)
    provider=ESMFeatures(settings.get('esm_cache'),settings.get('esm_weights'),settings.get('device','cpu'))
    audit=[]
    for row in rows:
        ident=row['id']
        record=qualify(row,paths,settings.get('verified_paths'))
        source=Path(row['source_dir'])
        seed=int(hashlib.sha256(('M0-42-'+ident).encode()).hexdigest()[:8],16)
        seed_all(seed)
        graph,mol=build_graph(source/f'{ident}_protein_refined.pdb',
                              source/f'{ident}_ligand_refined.sdf',provider,name=ident,matching=True)
        torch.save(graph,graph_path(graphs,ident))
        torch.save(mol,graphs/f'rdkit_ligand_{ident}.pt')
        audit.append(record)
    (out/'preparation.json').write_text(json.dumps(audit,indent=2)+'\n')
    n=settings.get('blocks',25)
    if not 0<=n<=25:
        raise ValueError('Expected 0–25 pretraining blocks')
    prior=AccessibleMultiScalePrior(rows,graphs,paths)
    for block in range(n):
        folder=poses/f'block_{block:02d}'
        folder.mkdir(parents=True,exist_ok=True)
        all_records=[]
        for i,row in enumerate(rows):
            fields,record=one(prior,i,block,500,poses)
            all_records.append(record)
            if record['status']!='PASS':
                (folder/'audit.json').write_text(json.dumps(all_records,indent=2)+'\n')
                raise RuntimeError(f'Infeasible accepted bank: {record}')
            np.savez_compressed(folder/f'{row["id"]}.npz',**{k:np.stack(v) for k,v in fields.items()})
            prior.cache.clear()
            prior.mol_cache.clear()
        (folder/'audit.json').write_text(json.dumps(all_records,indent=2)+'\n')
        marker={'manifest_sha256':digest(manifest),'complete_systems':len(rows),'failed_systems':0}
        (folder/'manifest.json').write_text(json.dumps(marker,indent=2)+'\n')
