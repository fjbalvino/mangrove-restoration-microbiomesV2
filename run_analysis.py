#!/usr/bin/env python3
"""Run the manuscript analyses from data, together or by numbered section."""
import argparse, datetime, json, os, shutil, subprocess, sys
from pathlib import Path

ROOT=Path(__file__).resolve().parent
MODULES=[ROOT/'workflow/lib']+[p for p in (ROOT/'workflow').iterdir() if p.is_dir()]
sys.path[:0]=list(map(str,MODULES))
os.environ['PYTHONPATH']=os.pathsep.join(map(str,MODULES))
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from study_io import load_inputs,cohort,run_python,write,dump,sha256

ORDER=['00','01','02','03','05','06','09','10','08']
NAMES={'00':'preflight','01':'environment_indices','02':'metagenomics','03':'taxonomic_structure',
       '04':'taxonomic_change_points','05':'functional_reference','06':'gene_associations',
       '08':'figures_tables','09':'environment_enrichment','10':'functional_cycles'}

def rscript(script,*args,log):
    if not shutil.which('Rscript'):raise RuntimeError('Install R and run environment/install_R.R first')
    with log.open('w') as f:subprocess.run(['Rscript',str(script),*map(str,args)],stdout=f,stderr=subprocess.STDOUT,check=True)

def section(number,paths,run,workers):
    d=run/'source_data';w=ROOT/'workflow'
    if number=='00':
        from preflight import calculate
        calculate(paths,d)
    elif number=='01':
        from build_indices import calculate as indices
        from environment import calculate as environment
        meta_file=indices(paths,d);m=cohort(meta_file);design=m.copy();design['plot']=design.profile_id;write(design.reset_index(),d/'sample_design.tsv')
        environment(paths['field'],m,d)
        work=run/'environment620';(work/'scripts_finales').mkdir(parents=True)
        shutil.copytree(w/'01_environment_indices/field_models',work/'scripts_finales',dirs_exist_ok=True)
        shutil.copytree(paths['field']/'config',work/'config')
        rscript(work/'scripts_finales/620_fisicoquimica_jerarquica.R','--input',paths['field']/'datos/Bacterias_Fisicos_y_nutrientes.xlsx','--out-root',work/'results',log=run/'logs/environment_models.log')
    elif number=='02':
        from prepare_genes import prepare
        from prepare_functional import calculate as functional
        functional(paths,cohort(d/'metadata.csv'),run/'functional_matrices')
        prepare(paths['genes'],d/'metadata.csv',run/'gene_models/prepared')
    elif number=='03':
        import pandas as pd
        from community import calculate
        m=cohort(d/'metadata.csv');env=pd.read_csv(d/'environment_51_plot_depth_means.tsv',sep='\t').set_index('sample_id')
        calculate(paths,m,env,d)
    elif number=='04':
        rscript(w/'03_taxonomic_structure/screen_taxa.R','--counts',paths['taxonomy'],'--metadata',d/'metadata.csv','--out',run/'taxonomic_screen',log=run/'logs/taxonomic_screen.log')
        rscript(w/'04_taxonomic_change_points/fit_titan.R','--counts',paths['taxonomy'],'--metadata',d/'metadata.csv','--candidates',run/'taxonomic_screen/candidate_taxa.tsv','--out',run/'titan',log=run/'logs/titan.log')
    elif number=='05':
        rscript(w/'05_functional_reference/05_01_composition_reference.R','--matrix_dir',paths['functional']/'matrices','--meta',d/'metadata.csv','--out_root',run/'functional_reference',log=run/'logs/composition_models.log')
    elif number=='06':
        from gene_results import calculate
        calculate(paths,run,d)
    elif number=='09':
        from enrichment import calculate
        calculate(paths,run,d)
    elif number=='10':
        from normalize_panel import calculate
        from stage_models import calculate as stages
        m=cohort(d/'metadata.csv');calculate(paths,m,d)
        work=run/'cycles';inputs=work/'datos';inputs.mkdir(parents=True)
        shutil.copyfile(d/'metadata.csv',inputs/'metadata.csv')
        for p in list(d.glob('*_normalized.tsv'))+[d/'scope.tsv',d/'eligibility.tsv']:shutil.copyfile(p,inputs/p.name)
        shutil.copyfile(paths['ko_dictionary'],inputs/'catalogo_kegg.tsv')
        result=work/'results'
        run_python(w/'10_functional_cycles/paired_cycles.py','--root',work,'--out',result,log=run/'logs/paired_cycles.log')
        for p in result.glob('*.tsv'):shutil.copyfile(p,d/p.name)
        shutil.copyfile(d/'profundidad_por_ciclo.tsv',d/'depth_by_cycle.tsv')
        shutil.copyfile(d/'eligibility.tsv',d/'catalogue_eligibility.tsv')
        stages(run,workers)
    elif number=='08':
        run_python(w/'08_figures_tables/render_figures.py','--run',run)
        run_python(w/'08_figures_tables/build_tables.py','--run',run,'--require-complete')

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--inputs',type=Path,required=True,help='Path to data/inputs.json')
    p.add_argument('--out',type=Path,help='New result directory; default local_runs/00_manuscript_TIMESTAMP')
    p.add_argument('--sections',default='all',help='all, or comma-separated section numbers, e.g. 00,01,03')
    p.add_argument('--workers',type=int,default=2);p.add_argument('--resume',action='store_true')
    a=p.parse_args()
    if a.workers<1:p.error('--workers must be positive')
    selected=ORDER if a.sections=='all' else a.sections.split(',')
    if any(s not in NAMES for s in selected):p.error('Unknown section; use '+','.join(NAMES))
    run=(a.out or ROOT/'local_runs'/('00_manuscript_'+datetime.datetime.now().strftime('%Y%m%d_%H%M%S'))).resolve()
    if run.exists() and not a.resume:p.error('Output exists; use a new directory or --resume')
    (run/'source_data').mkdir(parents=True,exist_ok=True);(run/'logs').mkdir(exist_ok=True)
    paths=load_inputs(a.inputs);state_file=run/'run_summary.json'
    state=json.loads(state_file.read_text()) if state_file.exists() else dict(input_config_sha256=sha256(a.inputs),completed_sections=[],section_names=NAMES)
    if state['input_config_sha256']!=sha256(a.inputs):p.error('Input configuration changed; start a new run')
    for number in selected:
        if number in state['completed_sections']:continue
        print(number,NAMES[number],flush=True);section(number,paths,run,a.workers)
        state['completed_sections'].append(number);dump(state,state_file)
    print('Results:',run)

if __name__=='__main__':main()
