"""Compute the remaining supplementary-table models; no archived results fallback."""
import argparse
import json
import shutil
import subprocess
from pathlib import Path
from study_io import REPO,OLD,load_inputs,verify_generated,run_python,dump,sha256


def calculate(inputs,run,workers):
    paths=load_inputs(inputs);verify_generated(run/'source_data')
    if not shutil.which('Rscript'):raise RuntimeError('Rscript is required for Kenward–Roger and vegan reproduction')
    subprocess.run(['Rscript','-e','for (p in c("readxl","data.table","lme4","pbkrtest","emmeans","ggplot2","patchwork","jsonlite","digest","clubSandwich","vegan","permute","dplyr")) if (!requireNamespace(p,quietly=TRUE)) stop("Missing R package: ",p)'],check=True)
    envrun=run/'environment620';(envrun/'scripts_finales').mkdir(parents=True)
    shutil.copytree(REPO/'vendor/environment620',envrun/'scripts_finales',dirs_exist_ok=True)
    shutil.copytree(paths['field']/'config',envrun/'config')
    with (run/'logs/environment_models.log').open('w') as f:
        subprocess.run(['Rscript',str(envrun/'scripts_finales/620_fisicoquimica_jerarquica.R'),'--input',str(paths['field']/'datos/Bacterias_Fisicos_y_nutrientes.xlsx'),'--out-root',str(envrun/'results')],stdout=f,stderr=subprocess.STDOUT,check=True)
    with (run/'logs/composition_sensitivity.log').open('w') as f:
        subprocess.run(['Rscript',str(OLD/'05_functional_reference/05_01_composition_reference.R'),'--matrix_dir',str(paths['functional']/'matrices'),'--meta',str(paths['metadata']),'--out_root',str(run/'functional_reference')],stdout=f,stderr=subprocess.STDOUT,check=True)
    run_python(REPO/'code/03_stage_models.py','--run',run,'--workers',workers,log=run/'logs/stage_models.log')
    run_python(REPO/'code/06_validate_gene_models.py','--inputs',inputs,'--run',run,log=run/'logs/gene_R_validation_driver.log')
    # Register every result used by the supplementary-table assembler.
    result_files=list((envrun/'results').rglob('tablas/*.csv'))+list((run/'functional_reference').rglob('tables/*.tsv'))
    result_files += [run/'source_data/stage_tests_5_variants.tsv',run/'source_data/stage_effects_5_variants.tsv']
    result_files += [run/'gene_R_validation_manifest.json',run/'gene_models/validation/validation_summary.json']
    executed=[envrun/'scripts_finales/620_fisicoquimica_jerarquica.R',OLD/'05_functional_reference/05_01_composition_reference.R',REPO/'code/03_stage_models.py',REPO/'code/06_validate_gene_models.py']
    dump(dict(status='PASS',scope='All supplementary-table numerical producers',
              code=[dict(name=p.name,sha256=sha256(p)) for p in executed],
              outputs=[dict(path=str(p.relative_to(run)),sha256=sha256(p)) for p in sorted(result_files)]),run/'full_tables_manifest.json')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--inputs',type=Path,required=True);p.add_argument('--run',type=Path,required=True);p.add_argument('--workers',type=int,default=2);a=p.parse_args();calculate(a.inputs,a.run.resolve(),a.workers)
