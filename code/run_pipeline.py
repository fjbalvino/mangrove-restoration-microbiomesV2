"""Run numerical analyses before rendering. No manuscript text is an input."""
from pathlib import Path
import argparse
import os
import shutil
from study_io import REPO,run_python

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--inputs',type=Path,required=True,help='inputs.json from 00_prepare_study.py')
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--mode',choices=['full','figures'],default='full')
    p.add_argument('--use-existing-models',action='store_true')
    p.add_argument('--workers',type=int,default=2)
    args=p.parse_args()
    if args.workers<1:p.error('--workers must be positive')
    if not __debug__:
        p.error('Do not use python -O: numerical validation includes assertions')
    if args.mode=='full' and not shutil.which('Rscript'):
        p.error('Full table reproduction requires Rscript (see environment/README.md). --mode figures explicitly limits execution to the eight-figure calculation.')
    if args.mode=='full' and args.use_existing_models:
        p.error('Full reproduction refits the gene models; --use-existing-models is limited to --mode figures')
    os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
    extra=['--use-existing-models'] if args.use_existing_models else []
    run_python(REPO/'code/01_compute_figure_data.py','--inputs',args.inputs,'--out',args.out,*extra)
    if args.mode=='full':run_python(REPO/'code/02_run_full_tables.py','--inputs',args.inputs,'--run',args.out,'--workers',args.workers)
    run_python(REPO/'code/render_figures.py','--run',args.out)
    run_python(REPO/'code/04_build_tables.py','--run',args.out,*(['--require-complete'] if args.mode=='full' else []))
    if args.mode=='full':run_python(REPO/'code/05_validate_outputs.py','--run',args.out,'--inputs',args.inputs)

if __name__ == '__main__':
    main()
