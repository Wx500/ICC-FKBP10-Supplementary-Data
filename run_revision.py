import argparse
import os
from pathlib import Path
from shutil import copy2
from subprocess import run


root = Path(__file__).resolve().parent
parser = argparse.ArgumentParser()
parser.add_argument('--rscript', default='Rscript')
parser.add_argument('--output', type=Path, default=root / 'reproduced_revision')
parser.add_argument('--use-archived-preservation', action='store_true')
args = parser.parse_args()
output = args.output.resolve()
source_data = output / 'source_data'
source_data.mkdir(parents=True, exist_ok=True)
environment = dict(os.environ, ICCA_PROJECT_ROOT=str(root), ICCA_REVISION_DIR=str(output),
                   ICCA_PRES_PERMUTATIONS='500')

if args.use_archived_preservation:
    for name in ('preservation_500.tsv', 'preservation_500.rds'):
        source = root / 'revision/source_data' / name
        destination = source_data / name
        if source != destination:
            copy2(source, destination)

steps = ['20_reviewer_sensitivity.R', '21_root_sensitivity.R', '22_revised_figures.R',
         '24_preservation_figure.R']
if not args.use_archived_preservation:
    steps.insert(0, '19_preservation.R')
for step in steps:
    print(f'Running {step}', flush=True)
    run([args.rscript, '--vanilla', str(root / 'scripts' / step)], cwd=root, env=environment, check=True)
