import numpy as np,pandas as pd,json
from pathlib import Path
r=Path(__file__).resolve().parent.parent;a=pd.read_csv(r/'validation/lmerTest_results.csv');rows=[];singular_mismatch=0
for (axis,model),tab in a.groupby(['axis','model']):
 with np.load(r/'models'/(axis+'_'+model+'.npz')) as arc:z={k:arc[k].copy() for k in arc.files}
 for _,v in tab.iterrows():
  i=int(v.feature_index);joint=v.contrast=='joint';j={'common':0,'slope5':0,'slope20':1,'slope40':2}.get(v.contrast,0)
  singular_mismatch+=bool(v.singular)!=bool(z['singular'][i])
  pred={'df':z['interaction_df'][i] if joint else z['df'][i,j],'p':z['interaction_p'][i] if joint else z['p'][i,j],'theta':z['theta'][i],'sigma':z['sigma'][i]}
  if not joint:
   for k in ['estimate','se','ci_low','ci_high']:pred[k]=z[k][i,j]
  for k,w in pred.items():rows.append({'axis':axis,'model':model,'contrast':v.contrast,'feature_index':i,'quantity':k,'R':v[k],'Python':w,'abs_diff':abs(v[k]-w),'relative_diff':abs(v[k]-w)/max(abs(v[k]),1e-12)})
b=pd.DataFrame(rows);b.to_csv(r/'validation/R_python_comparison.tsv',sep='\t',index=False)
print(b.groupby('quantity').agg(max_absolute=('abs_diff','max'),max_relative=('relative_diff','max')).to_string());print('Worst_df',b[b.quantity=='df'].nlargest(5,'abs_diff').to_string(index=False));print('R_warning_rows',a.warnings.notna().sum());print('R_singular',a.singular.value_counts().to_dict());print('R_details',a[a.warnings.notna()][['axis','feature_index','warnings']].drop_duplicates().head(8).to_string(index=False))
report={'model_fits':len(a[['axis','feature_index','model']].drop_duplicates()),'contrasts':len(a),'singularity_classification_mismatches':singular_mismatch,'max_differences':b.groupby('quantity').abs_diff.max().to_dict(),'status':'PASS' if (b[b.quantity=='p'].abs_diff.max()<1e-4 and b[b.quantity=='estimate'].abs_diff.max()<1e-4 and b[b.quantity=='df'].abs_diff.max()<.02 and singular_mismatch==0) else 'REVIEW'}
(r/'validation/validation_summary.json').write_text(json.dumps(report,indent=2)+'\n');print(report)
