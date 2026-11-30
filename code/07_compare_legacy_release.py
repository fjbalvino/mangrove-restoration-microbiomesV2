"""Optional numerical regression audit against a previous release (never rendering input)."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from study_io import dump, load_inputs


def compare(run, legacy, inputs):
    checks=[]
    definitions=[('stage_tests_5_variants.tsv',['variant','KO','target']),
                 ('beta_panorama.tsv',['matriz','factor']),
                 ('beta_profundidad.tsv',['matriz','sitio']),
                 ('profundidad_437_sensibilidades.tsv',['variant','KO']),
                 ('convergencia_437_sensibilidades.tsv',['variant','KO']),
                 ('functional_core_plot_mean_summary.tsv',['locality','restoration4'])]
    for name,keys in definitions:
        a=pd.read_csv(run/'source_data'/name,sep='\t').set_index(keys).sort_index()
        b=pd.read_csv(legacy/name,sep='\t').set_index(keys).sort_index()
        pd.testing.assert_index_equal(a.index,b.index)
        cols=a.select_dtypes(include=np.number).columns.intersection(b.select_dtypes(include=np.number).columns)
        for c in cols:np.testing.assert_allclose(a[c],b[c],atol=1e-8,rtol=1e-8,equal_nan=True,err_msg=name+': '+c)
        checks.append(dict(file=name,rows=len(a),columns=list(cols),status='PASS'))
    paths=load_inputs(inputs)
    fresh=list((run/'environment620/results').rglob('14_pruebas_KR_FDR18.csv'))
    original=list((paths['field']/'resultados_finales').rglob('14_pruebas_KR_FDR18.csv'))
    if len(fresh)!=1 or len(original)!=1:raise ValueError('Ambiguous environmental comparison run')
    keys=['variable','test'];a=pd.read_csv(fresh[0]).set_index(keys).sort_index();b=pd.read_csv(original[0]).set_index(keys).sort_index()
    errors={}
    for c in ['F','df_num','df_den','p','q_BH_18']:
        np.testing.assert_allclose(a[c],b[c],atol=1e-6,rtol=1e-5,err_msg=c)
        errors[c]=float(abs(a[c]-b[c]).max())
    checks.append(dict(file='14_pruebas_KR_FDR18.csv',tests=len(a),max_absolute_errors=errors,status='PASS'))
    dump(dict(status='PASS',comparisons=checks),run/'legacy_numeric_comparison.json')
    print('PASS: previous-release numerical regression audit')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--run',type=Path,required=True)
    p.add_argument('--legacy-data',type=Path,required=True)
    p.add_argument('--inputs',type=Path,required=True)
    a=p.parse_args();compare(a.run.resolve(),a.legacy_data.resolve(),a.inputs.resolve())
