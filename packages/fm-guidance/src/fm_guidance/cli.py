"""Run the same package workflows from YAML."""
import argparse
from dataclasses import asdict
from importlib.metadata import version
from pathlib import Path
import numpy as np
import yaml

from . import GuidanceModel
from .preparation import prepare


def make_system(config,model):
    return model.prepare_system(**{k:v for k,v in config.items() if k in
        ('protein','ligand','graph','graph_ligand','esm_cache','esm_weights','protein_indices','ligand_indices')})


def run_inference(cfg,command):
    model=GuidanceModel.from_checkpoint(cfg['checkpoint'],cfg.get('device','cpu'),cfg.get('weights'))
    system=make_system(cfg,model)
    with np.load(cfg['coordinates']) as arrays:
        p,q=arrays['protein_positions'],arrays['ligand_positions']
    result=(model.predict(system,p,q,cfg.get('flow_time',0.)) if command=='predict'
            else model.integrate(system,p,q,cfg.get('steps',200)))
    dest=Path(cfg['output'])
    dest.parent.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(dest,**asdict(result))


def run_evaluation(cfg, model=None):
    """Evaluate a held-out pose bank against its prepared graph and molecule."""
    import torch
    from rdkit import Chem

    from .evaluation import local_guidance

    model = model or GuidanceModel.from_checkpoint(
        cfg['checkpoint'], cfg.get('device', 'cpu'), cfg.get('weights')
    )
    system = make_system(cfg, model)
    ligand = Chem.RemoveHs(torch.load(cfg['graph_ligand'], map_location='cpu', weights_only=False))
    output = Path(cfg['output'])
    output.parent.mkdir(parents=True, exist_ok=True)
    local_guidance(model, system, cfg['evaluation_bank'], ligand, output)


def main():
    parser=argparse.ArgumentParser(prog='fm-guidance',description=__doc__)
    parser.add_argument('--version', action='version', version=f'%(prog)s {version("FM-Guidance")}')
    parser.add_argument('command', choices=['prepare', 'train', 'finetune', 'predict', 'integrate', 'evaluate'])
    parser.add_argument('--config',type=Path,required=True)
    parser.add_argument("--resume",action="store_true",help="Resume a matching train checkpoint")
    args=parser.parse_args()
    if args.resume and args.command!='train':
        parser.error('--resume applies to train')
    try:
        cfg = yaml.safe_load(args.config.read_text(encoding='utf-8'))
        if not isinstance(cfg, dict):
            raise ValueError('configuration must contain a YAML mapping')
        dispatch(cfg, args)
    except (OSError, ValueError, KeyError, yaml.YAMLError) as exc:
        parser.exit(2, f'fm-guidance {args.command}: {exc}\n')


def dispatch(cfg, args):
    if args.command=='prepare':
        prepare(cfg.get('prepare',cfg))
    elif args.command=='train':
        from .training import train
        from .evaluation import atomic_validation
        paths=cfg['paths']
        validation=atomic_validation(paths['validation_manifest']) if paths.get('validation_manifest') else None
        train(args.config,paths['manifest'],paths['graphs'],paths['poses'],paths['output'],
              resume=args.resume or paths.get('resume',False),device=paths.get('device','cuda'),validation=validation)
    elif args.command=='finetune':
        import torch
        from rdkit import Chem
        from .finetuning import finetune
        from .evaluation import local_guidance
        checkpoint=finetune(cfg)
        model=GuidanceModel.from_checkpoint(checkpoint,cfg.get('device','cuda'),weights='raw')
        ident=cfg['system']
        graph=Path(cfg['graphs'])/f'heterograph_{ident}.pt'
        ligand=Chem.RemoveHs(torch.load(graph.with_name(f'rdkit_ligand_{ident}.pt'),map_location='cpu',weights_only=False))
        system=model.prepare_system(graph=graph,graph_ligand=ligand)
        local_guidance(model,system,cfg['evaluation_bank'],ligand,Path(cfg['output'])/'held_out_guidance.csv')
    elif args.command == 'evaluate':
        run_evaluation(cfg)
    else:
        run_inference(cfg,args.command)


if __name__=='__main__':
    main()
