"""Run the manuscript reproduction in dependency order using the active Python."""
from pathlib import Path
import argparse
import subprocess
import sys
ROOT = Path(__file__).resolve().parent.parent

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--archive', type=Path, help='Install the released supplementary ZIP first')
    args = p.parse_args()
    def run(script, *extra):
        subprocess.run([sys.executable, str(ROOT / 'code' / script), *map(str, extra)],
                       cwd=ROOT, check=True)
    if args.archive:
        run('prepare_inputs.py', args.archive.resolve())
    if not (ROOT / 'inputs/editorial_content.json').exists():
        p.error('Supply --archive or run code/prepare_inputs.py first')
    if not __debug__:
        p.error('Do not use python -O: numerical validation includes assertions')
    for script in ('extract_environment_aggregates.py', 'verify_panel_summaries.py',
                   'render_figures.py', 'build_documents.py'):
        print(f'Running {script}', flush=True)
        run(script)

if __name__ == '__main__':
    main()
