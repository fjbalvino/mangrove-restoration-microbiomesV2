"""Run analyses 35–40 and produce intermediate Fig. 3, Fig. 4, S6, S9, S10 and Tables S3/S6."""
import argparse
from pathlib import Path
import subprocess
import sys
import shutil

if not __debug__:
    sys.exit("Run without -O")
base = Path(__file__).resolve().parent / 'workflow/05_functional_reference'
local = base / '35_38_local_synthesis'
shared = base / '39_40_shared_repertoire'
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--inputs', type=Path, required=True)
parser.add_argument('--out', type=Path, required=True)
args = parser.parse_args()
args.out.mkdir(exist_ok=False, parents=True)
prev = args.out/'local'
now = args.out/'shared'
figs = args.out/'figures'


def run(script, *flags):
    subprocess.run([sys.executable,'-B',script,*flags],check=True)


run(local/'run_all.py','--inputs',args.inputs,'--out',prev)
run(shared/'run.py','--inputs',args.inputs,'--previous',prev,'--out',now)
run(shared/'tables.py',prev,now,args.out/'tables')
run(local/'supplementary_figures.py','--a35',next(prev.glob('35_*[0-9]')),
    '--a36',next(prev.glob('36_*[0-9]')),'--out',figs)
for ext in ['pdf','png']:
    shutil.copyfile(prev/'figura'/('Conserved_reference.'+ext),figs/('Figure_4.'+ext))
    for name in ['Figure_3','Figure_S6']:
        shutil.copyfile(next(now.glob('40_*[0-9]'))/(name+'.'+ext),figs/(name+'.'+ext))
print('Completed analyses 35–40:',args.out)

print('For the final six-panel Figure 3 and Supplementary Data 2 follow workflow/05_functional_reference/40B_ecological_integration/README.md')
