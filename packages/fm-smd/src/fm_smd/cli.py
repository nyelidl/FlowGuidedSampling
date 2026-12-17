"""Command-line access to the same FM-SMD runner as the Python API."""
import argparse
import json
from .simulation import run


def main():
    parser=argparse.ArgumentParser(prog='fm-smd')
    subs=parser.add_subparsers(dest='command',required=True)
    for cmd in ('run','resume'):
        sub=subs.add_parser(cmd)
        sub.add_argument('--config',required=True)
        sub.add_argument('--stop-after-ps',type=float)
        if cmd=='resume':
            sub.add_argument('--checkpoint',required=True)
    args=parser.parse_args()
    print(json.dumps(run(args.config,checkpoint=getattr(args,'checkpoint',None),
                         stop_after_ps=args.stop_after_ps),indent=2))


if __name__=='__main__':
    main()
