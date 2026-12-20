"""Headless command line plus the existing no-argument GUI launch."""
import argparse
import json
from pathlib import Path
import sys


def parser():
    command = argparse.ArgumentParser(prog='juspace',description='JuSpace v2.1: desktop GUI or headless analysis.')
    sub = command.add_subparsers(dest='command')
    sub.add_parser('gui',help='Open the desktop GUI (also the default with no arguments).')
    run = sub.add_parser('run',help='Run one analysis and save MAT, CSV, JSON, and applicable NIfTI outputs.')
    run.add_argument('--config',type=Path,help='Saved GUI JSON settings; use instead of individual analysis arguments.')
    run.add_argument('--set1',nargs='+',help='First-set image paths, directory, or quoted glob.')
    run.add_argument('--set2',nargs='+',help='Second-set inputs, ordered to match set 1 for paired designs.')
    run.add_argument('--templates',nargs='+',help='Template paths/directories/globs; defaults to all PET/cellular maps.')
    run.add_argument('--atlas',type=Path,help='Atlas NIfTI; defaults to Neuromorphometrics.')
    run.add_argument('--design',type=int,choices=range(1,9),default=3,help='Original JuSpace study-design number 1–8 (default: 3).')
    run.add_argument('--metric',choices=('spearman','pearson','regression'),default='spearman')
    run.add_argument('--permutations',type=int,default=1000)
    run.add_argument('--adjust-t1',action='store_true')
    run.add_argument('--t1',help='Custom T1 probability image, optionally with an SPM volume suffix.')
    run.add_argument('--seed',type=int,default=0)
    run.add_argument('--output-dir',type=Path,default=Path('outputs'))
    run.add_argument('--name',default='JuSpace')
    run.add_argument('--quiet',action='store_true',help='Suppress progress; final result location is still printed as JSON.')
    return command


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    args = parser().parse_args(argv)
    if args.command in (None,'gui'):
        from .gui import main as gui_main
        gui_main()
        return 0
    try:
        from .api import analyze
        progress = (lambda text:None) if args.quiet else lambda text:print(text,file=sys.stderr,flush=True)
        if args.config:
            # Avoid silently ignoring flags when config and individual options
            # conflict. --quiet is the only flag that can accompany --config.
            permitted = {'--config','--quiet'}
            conflicts = [word.split('=',1)[0] for word in argv if word.startswith('--') and word.split('=',1)[0] not in permitted]
            if conflicts:
                raise ValueError('--config cannot be combined with analysis flags: '+', '.join(conflicts))
            from .analysis import load_analysis,run_analysis
            settings,_ = load_analysis(args.config)
            Path(settings['output_dir']).mkdir(parents=True,exist_ok=True)
            result = run_analysis(settings,progress=progress)
        else:
            if not args.set1:
                raise ValueError('Provide --set1 or --config.')
            templates = 'all' if args.templates in (None,['all']) else args.templates
            result = analyze(args.set1,set2=args.set2,templates=templates,atlas=args.atlas,
                design=args.design,metric=args.metric,permutations=args.permutations,adjust_t1=args.adjust_t1,
                t1=args.t1,seed=args.seed,output_dir=args.output_dir,name=args.name,progress=progress)
        print(json.dumps({'saved_path':result['saved_path'],'result_shape':list(result['res'].shape)}))
        return 0
    except KeyboardInterrupt:
        print('Analysis cancelled.',file=sys.stderr)
        return 130
    except Exception as error:
        print(f'JuSpace: {error}',file=sys.stderr)
        return 1


if __name__ == '__main__':
    raise SystemExit(main())
