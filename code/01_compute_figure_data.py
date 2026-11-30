"""Calculate every input of the five main and three supplementary figures."""
import argparse
import datetime
import platform
import shutil
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from study_io import REPO,ECO,cohort,load_inputs,dump,write,sha256,run_python
from calculate_environment import calculate as environment
from calculate_panel import calculate as panel
from calculate_community import calculate as community
from calculate_genes import calculate as genes


def compute(manifest,out,refit=True):
    if not __debug__:raise ValueError('Do not use python -O: upstream assertions are required')
    paths=load_inputs(manifest);out=Path(out).resolve()
    if out.exists():raise ValueError('Choose a new result directory to prevent mixed runs')
    data=out/'source_data';data.mkdir(parents=True);(out/'logs').mkdir()
    m=cohort(paths['metadata'])
    design=m.copy();design['plot']=design.profile_id
    write(design.reset_index(),data/'sample_design.tsv')
    print('Reconstructing environmental measurements',flush=True)
    env=environment(paths['field'],m,data)
    print('Reconstructing annotations and five normalizations',flush=True)
    panel(paths,m,data)
    print('Computing community, diversity, core and chemistry results',flush=True)
    community(paths,m,env,data)
    work=out/'cycles';d=work/'datos';d.mkdir(parents=True)
    shutil.copyfile(paths['metadata'],d/'003_metadata_integrada_canon_51.csv')
    write(m.reset_index(),d/'samples.tsv')
    for f in data.glob('*_normalized.tsv'):shutil.copyfile(f,d/f.name)
    for name in ['eligibility.tsv','scope.tsv']:shutil.copyfile(data/name,d/name)
    shutil.copyfile(paths['ko_dictionary'],d/'catalogo_kegg.tsv')
    print('Recomputing exact paired and reference tests',flush=True)
    results=work/'resultados/30_replicar_ciclos'
    run_python(ECO/'30_replicar_ciclos.py','--root',work,'--out',results,'--sin-figuras','--sin-control-piloto',log=out/'logs/cycles.log')
    for f in results.glob('*.tsv'):shutil.copyfile(f,data/f.name)
    shutil.copyfile(data/'profundidad_por_ciclo.tsv',data/'depth_by_cycle.tsv')
    shutil.copyfile(data/'eligibility.tsv',data/'catalogue_eligibility.tsv')
    print('Recomputing gene models, complete BH families and enrichment',flush=True)
    genes(paths,out,data,refit)
    files=[dict(path=str(f.relative_to(out)),bytes=f.stat().st_size,sha256=sha256(f)) for f in sorted(data.iterdir()) if f.is_file()]
    code=[dict(path=str(f.relative_to(REPO)),sha256=sha256(f)) for folder in ['code','vendor'] for f in sorted((REPO/folder).rglob('*')) if f.suffix in ['.py','.R','.sh']]
    dump(dict(status='PASS',schema='computed-figure-data-v1',created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),input_manifest_sha256=sha256(manifest),gene_models='refitted_from_selected_CLR' if refit else 'complete_model_tables_BH_recalculated',samples=len(m),profiles=int(m.profile_id.nunique()),outputs=files,code=code,runtime=dict(python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__),scope='Eight figure inputs and their numerical analyses. Full supplementary-table release additionally requires 02_run_full_tables.py.'),out/'analysis_manifest.json')
    return out


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--inputs',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--use-existing-models',action='store_true',help='Recalculate complete BH families from model P values, without refitting')
    a=p.parse_args();compute(a.inputs,a.out,not a.use_existing_models)
