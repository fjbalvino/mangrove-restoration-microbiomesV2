"""Enrich KO/PFAM terms and modules from newly fitted gene associations."""
import sys as _sys
from pathlib import Path as _Path
_repo = next(p for p in _Path(__file__).resolve().parents if (p/'workflow/lib').is_dir())
_sys.path[:0] = [str(_repo/'workflow/lib')] + [str(p) for p in (_repo/'workflow').iterdir() if p.is_dir()]
from pathlib import Path
import pandas as pd
from study_io import WORKFLOW,run_python,write
from gene_results import EXAMPLES

def calculate(paths,run,out):
    source=run/'gene_models'
    ora=run/'enrichment';single=run/'enrichment_single_KO'
    for dest,extra in [(ora,[]),(single,['--single-ko'])]:
        run_python(WORKFLOW/'09_environment_enrichment/explore_enrichment.py','--source',source,'--output',dest,*extra,log=run/f'logs/{dest.name}.log')
        run_python(WORKFLOW/'09_environment_enrichment/explore_modules.py','--source',source,'--reference',paths['enrichment']/'reference','--output',dest,*extra,log=run/f'logs/{dest.name}_modules.log')
    terms=pd.read_csv(ora/'primary_enriched_terms.tsv',sep='\t')
    sk=pd.read_csv(single/'all_ORA_tests.tsv.gz',sep='\t').query('gene_q_cutoff==0.1')
    terms=terms.merge(sk[['axis','ontology','direction','term','q_ora_global','enriched_exploratory']].rename(columns={'q_ora_global':'q_ora_single_KO','enriched_exploratory':'retained_single_KO'}),on=['axis','ontology','direction','term'],how='left',validate='one_to_one')
    names=pd.read_csv(paths['enrichment']/'reference/kegg_ko_names.tsv',sep='\t',header=None,names=['term','name']);names.term=names.term.str.replace('ko:','',regex=False)
    terms=terms.merge(names,on='term',how='left',validate='many_to_one')
    write(terms,out/'environment_primary_enriched_terms.tsv')
    selected=[]
    for term,label in EXAMPLES:
        z=terms[terms.term.eq(term)&terms.ontology.eq('KO')&terms.axis.eq('moisture_stress_PC1')&terms.direction.eq('negative')]
        if len(z)!=1:raise ValueError(f'Selected term does not meet primary reporting criteria: {term}')
        row=z.iloc[0].to_dict();row['function']=label;selected.append(row)
    write(pd.DataFrame(selected),out/'environment_selected_function_enrichment.tsv')
    write(terms.groupby(['axis','ontology','direction']).agg(enriched_terms=('term','size'),retained_gene_q005=('retained_gene_q005','sum'),retained_single_KO=('retained_single_KO','sum')).reset_index(),out/'environment_enrichment_counts.tsv')
    modules=pd.read_csv(ora/'primary_enriched_modules.tsv',sep='\t')
    sm=pd.read_csv(single/'all_module_ORA_tests.tsv.gz',sep='\t').query('gene_q_cutoff==0.1')
    modules=modules.merge(sm[['axis','direction','module','q_ora_modules','enriched_exploratory']].rename(columns={'q_ora_modules':'q_ora_single_KO','enriched_exploratory':'retained_single_KO'}),on=['axis','direction','module'],how='left',validate='one_to_one')
    write(modules,out/'environment_candidate_modules.tsv')
