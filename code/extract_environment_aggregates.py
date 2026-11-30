"""Re-extract reported aggregates from the included frozen document snapshots.

This does not refit gene/environment models or reconstruct sample-by-rule evidence.
Paragraph locations are zero-based and apply only to these identified snapshots.
"""
from pathlib import Path
import json
import pandas as pd
ROOT=Path(__file__).resolve().parent.parent
DATA=ROOT/'source_data'
P=ROOT/'provenance/source_snapshots'
docs={key:json.loads((P/(key+'.json')).read_text()) for key in
      ('source_main','source_supplement','reanalysis')}

def save(rows,name):
    pd.DataFrame(rows).to_csv(DATA/name,sep='\t',index=False)

def text(key,i):return docs[key]['paragraphs'][i]['text'].strip()
def cells(start,n,width):
    z=[text('source_supplement',i) for i in range(start,start+n*width)]
    return [z[i:i+width] for i in range(0,len(z),width)]
def integer(s):return int(s.replace(',',''))

rows=[]
for vals in cells(697,6,6):
    rows.append(dict(zip(['predictor','common_q10','depth5_q10','depth20_q10','depth40_q10','interaction_q10'],[vals[0],*[integer(x) for x in vals[1:]]])))
assert sum(x['common_q10'] for x in rows)==42222
assert sum(sum(x[k] for k in ['depth5_q10','depth20_q10','depth40_q10']) for x in rows)==63942
assert sum(x['interaction_q10'] for x in rows)==1234
save(rows,'environment_gene_discoveries.tsv')

rows=[]
for vals in cells(755,6,6):
    rows.append(dict(zip(['predictor_group','family','tests','usable','discoveries_q10','minimum_q'],[vals[0],vals[1],*[integer(x) for x in vals[2:5]],float(vals[5])])))
save(rows,'environment_gene_test_families.tsv')
save([
 {'family':'Distinct genes across environmental families','q10':48580,'q05':29326},
 {'family':'Common slope associations','q10':42222,'q05':24180},
 {'family':'Depth specific associations','q10':63942,'q05':26628},
 {'family':'Predictor by depth interactions','q10':1234,'q05':0},
],'environment_gene_sensitivity_counts.tsv')
assert all(x in text('source_supplement',733) for x in ['48,580','29,326','24,180','26,628'])

rows=[]
for vals in cells(245,5,4):
    rows.append(dict(zip(['axis','inputs','major_loadings','higher_scores'],vals)))
save(rows,'environment_axes_definition.tsv')

rows=[]
for vals in cells(1198,11,7):
    rows.append(dict(zip(['module','axis_sign','associated_genes','distinct_KOs','fold_enrichment','q_primary','q_single_KO'],[vals[0],vals[1],integer(vals[2]),integer(vals[3]),float(vals[4]),float(vals[5]),vals[6]])))
save(rows,'environment_candidate_modules.tsv')
assert all(x in text('source_main',55) for x in ['2.89','2.09','1.83'])
save([
 {'function':'Starch binding','annotation':'SusD starch-binding proteins','axis':'NDMI','direction':'negative','fold_enrichment':2.89,'reporting_enrichment_q_max':0.10,'source_paragraph':55},
 {'function':'Sugar transport binding','annotation':'Multiple-sugar binding proteins','axis':'NDMI','direction':'negative','fold_enrichment':2.09,'reporting_enrichment_q_max':0.10,'source_paragraph':55},
 {'function':'Cellulose hydrolysis','annotation':'Endoglucanases','axis':'NDMI','direction':'negative','fold_enrichment':1.83,'reporting_enrichment_q_max':0.10,'source_paragraph':55},
],'environment_selected_function_enrichment.tsv')
save([
 {'axis':'Vegetation–landscape','enriched_contrasts_q10':0},
 {'axis':'Surface-water signal','enriched_contrasts_q10':11},
 {'axis':'NDMI','enriched_contrasts_q10':44},
 {'axis':'Physicochemistry','enriched_contrasts_q10':5},
 {'axis':'Nutrients–sulfide','enriched_contrasts_q10':42},
],'environment_enrichment_counts.tsv')
assert '54 de las 90' in text('reanalysis',343) and '52' in text('reanalysis',343)
save([{'nominal_depth_cm':40,'rules_evaluated':90,'conserved_plots':3,'rules_in_all_conserved':54,'degraded_plots':3,'shared_rules_in_all_degraded':52,'source_document':docs['reanalysis']['document_url'],'source_paragraph_zero_based':343}],'deep_reference_rules_reported.tsv')
save([
 {'file':'environment_gene_discoveries.tsv','document':'source_supplement','paragraphs':'690–733','status':'Extracted from archived document cells; no model refitting'},
 {'file':'environment_gene_test_families.tsv','document':'source_supplement','paragraphs':'748–791','status':'Extracted from archived document cells; no model refitting'},
 {'file':'environment_gene_sensitivity_counts.tsv','document':'source_supplement','paragraphs':'733','status':'Reported aggregate thresholds; unique genes are not summed contrast counts'},
 {'file':'environment_axes_definition.tsv','document':'source_supplement','paragraphs':'240–265','status':'Archived orientations retained'},
 {'file':'environment_candidate_modules.tsv','document':'source_supplement','paragraphs':'1190–1274','status':'Exploratory; no module survives single-KO enrichment sensitivity'},
 {'file':'environment_selected_function_enrichment.tsv','document':'source_main','paragraphs':'54–57','status':'Reported rounded fold enrichments, not newly estimated; exact q and confidence intervals not supplied here'},
 {'file':'environment_enrichment_counts.tsv','document':'source_main','paragraphs':'54','status':'Reported counts of term-axis-direction contrasts'},
 {'file':'deep_reference_rules_reported.tsv','document':'reanalysis','paragraphs':'343,538','status':'Reported conservative component rule summary; full sample-by-rule evidence not reproduced in this package'},
],'new_source_table_provenance.tsv')

# The marker-level source data are unchanged. Add a compact table for every
# main-figure biochemical example and the rbcL sensitivity correction.
dep=pd.read_csv(DATA/'profundidad_437_sensibilidades.tsv',sep='\t')
sel=dep[dep.KO.isin(['K00284','K15864','K11180','K00937','K01601'])].copy()
sel.to_csv(DATA/'illustrative_marker_sensitivity.tsv',sep='\t',index=False)
# Preserve the rounded archived environmental model cells verbatim.
save([dict(zip(['variable','global_F','global_df','global_P','global_q',
                'interaction_F','interaction_P','interaction_q'], vals))
      for vals in cells(985,9,8)], 'archived_environment_stage_tests.tsv')
save([dict(zip(['variable','singular','converged','max_abs_residual','skewness',
                'excess_kurtosis','SD_ratio','flag'], vals))
      for vals in cells(1067,9,8)], 'archived_environment_diagnostics.tsv')
prov=pd.read_csv(DATA/'new_source_table_provenance.tsv',sep='\t')
extra=pd.DataFrame([
 {'file':'archived_environment_stage_tests.tsv','document':'source_supplement',
  'paragraphs':'977–1056','status':'Rounded archived joint stage and interaction tests; 171 field observations, not 51 metagenomes'},
 {'file':'archived_environment_diagnostics.tsv','document':'source_supplement',
  'paragraphs':'1059–1138','status':'Archived diagnostic flags; no new fits'},
])
pd.concat([prov,extra],ignore_index=True).to_csv(DATA/'new_source_table_provenance.tsv',sep='\t',index=False)
print('Archived aggregates re-extracted; normalized marker source matrices unchanged.')
