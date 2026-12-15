"""Integrate the V2 catalogue, site rankings, environmental screens and component evidence."""
from pathlib import Path
import sys, json, hashlib, re, platform
import numpy as np
import pandas as pd

if not __debug__:
    raise RuntimeError('Do not use -O')
data, mat, core, art, out = map(Path,sys.argv[1:])
here = Path(__file__).resolve().parent
sites = ['Carmen','Cozumel','Tuxpan']
key = ['layer','id']

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

used = {}
def read(p):
    used[p] = digest(p)
    return pd.read_csv(p,sep=',' if p.suffix=='.csv' else '\t',keep_default_na=False)

def write(df,name):
    df.to_csv(out/(name+'.tsv'),sep='\t',index=False,float_format='%.11g')

a = read(core/'features.tsv')
assert used[core/'features.tsv']==json.loads((core/'manifest.json').read_text())['outputs']['features.tsv']
cfg = json.loads((here/'inputs.json').read_text())
m = read(data/'39/resultados/01_diseno.csv').set_index('sample_id')
assert m.index.is_unique and len(m)==51 and m.groupby('profile_id').size().tolist()==[3]*17
assert m.groupby('profile_id').depth_cm.apply(lambda x:sorted(x)==[5,20,40]).all()
assert m.groupby('profile_id')[['estadio','locality']].nunique().eq(1).all().all()
assert m.groupby(['locality','estadio','depth_cm']).ngroups==45
t = read(art/'locality_features.tsv').rename(columns={'capa':'layer'})
t = t[key+['q_BH','nucleo','share_pct','cycle','top_site','depths_top','stages_top']+
      ['dCLR2_'+s for s in sites]].drop_duplicates()
f = a.merge(t,on=key,validate='1:1',suffixes=('','_old'))
assert len(f)==len(a)==14992
np.testing.assert_allclose(f.share_pct,f.pop('share_pct_old'),atol=1e-10)
assert (f.group.isin(['II','III'])==(f.q_BH<=.05)).all()
assert (f.group.isin(['I','II'])==f.nucleo).all()
f = f.merge(read(here/'screens.tsv'),on=key,how='left',validate='1:1').fillna({'screens':''})
assert (f.screens=='no_label').sum()==60
by_layer, cell_tables, vertical = [], [], []
for layer, g in f.groupby('layer'):
    raw = read(mat/(layer+'_complete_RPK.tsv')).set_index(layer)
    assert raw.index.is_unique and set(raw)==set(m.index)
    x = raw.loc[g.id,m.index].T
    np.testing.assert_array_equal((x>0).sum(),g.prevalence)
    y = np.log2(1+x)
    y = y.sub(y.mean(axis=1),axis=0)
    cells = y.groupby([m.locality,m.estadio,m.depth_cm]).mean()
    means = cells.groupby(level=0).mean().loc[sites]
    np.testing.assert_allclose((means-means.mean()).values.T,g[['dCLR2_'+s for s in sites]],atol=1e-8)
    assert (means.idxmax().values==g.top_site.values).all()
    cube = np.stack([cells.loc[s].sort_index().values for s in sites])
    wins = cube > (np.sort(cube,axis=0)[-2]+1e-10)
    g = g.copy()
    g['all_9_references'] = (x.loc[m.estadio=='C']>0).all().values
    for j,s in enumerate(sites):
        g['wins_'+s] = wins[j].sum(axis=0)
        g['detections_'+s] = (x.loc[m.locality==s]>0).sum().values
        g['vertical_'+s] = (cells.loc[s].xs(40,level='depth_cm')-
                             cells.loc[s].xs(5,level='depth_cm')).mean().values
    g['winning_cells'] = wins.sum(axis=1)[means.values.argmax(0),np.arange(len(g))]
    # A positive-only rank is available only where all three sites have detections.
    present = y.where(x>0).groupby([m.locality,m.estadio,m.depth_cm]).mean()
    positive = np.stack([present.loc[s].sort_index().values for s in sites])
    observed = np.isfinite(positive).all(axis=0)
    pos_wins = (positive > (np.sort(positive,axis=0)[-2]+1e-10)) & observed[None,:,:]
    g['positive_cells'] = observed.sum(axis=0)
    g['positive_wins'] = pos_wins.sum(axis=1)[means.values.argmax(0),np.arange(len(g))]
    table = g[key].copy()
    for j,(stage,depth) in enumerate(cells.loc[sites[0]].sort_index().index):
        table[f'{stage}_{depth}'] = np.where(wins[:,j].any(axis=0),
            np.array(sites)[cube[:,j].argmax(axis=0)],'tie')
    cell_tables.append(table)
    profiles = g[key].copy()
    for profile, block in m.groupby('profile_id'):
        sample = block.reset_index().set_index('depth_cm').sample_id
        profiles[profile] = (y.loc[sample[40]]-y.loc[sample[5]]).values
    vertical.append(profiles)
    by_layer.append(g)
f = pd.concat(by_layer,ignore_index=True)
env = read(data/'source_data/environment_primary_enriched_terms.tsv').rename(columns={'ontology':'layer','term':'id'})
assert len(env)==91
linked = env.merge(f[key+['group','top_site','q_BH','winning_cells']],on=key,how='left',validate='m:1')
f['environment_hit'] = pd.MultiIndex.from_frame(f[key]).isin(pd.MultiIndex.from_frame(env[key]))
quant = read(art/'five_quantifications.tsv').rename(columns={'KO':'id'})
quant['layer']='KO'
assert len(quant)==437
f = f.merge(quant,on=key,how='left',validate='1:1')
f['same_leader_both_scales'] = (f.top_site==f.primary).where(f.primary.notna())
h = f[f.group.isin(['II','III'])].copy()
assert h.groupby(['layer','group']).size().tolist()==[662,2061,773,2031]
h['all_51']=h.prevalence.eq(51)
h['all_margins']=h.depths_top.eq(3)&h.stages_top.eq(5)
summary = h.groupby(['layer','group','top_site']).agg(n=('id','size'),detected_all=('all_51','sum'),
    in_all_references=('all_9_references','sum'),share_pct=('share_pct','sum'),
    environment_hits=('environment_hit','sum'),leads_all_margins=('all_margins','sum'),
    median_cells=('winning_cells','median')).reset_index()

# Cycle and cellular screens overlap. Keep all denominators and both groups.
parts=[]
for col,sep in [('cycle',';'),('screens','|')]:
    z=f[f[col].ne('') & f[col].ne('no_label')].copy()
    z['category']=z[col].str.split(sep,regex=False)
    parts.append(z.explode('category'))
categories=pd.concat(parts)
assert categories.query('category=="C"').shape[0]==253
rows=[]
for (db,category),z in categories.groupby(['layer','category']):
    for group in ['I','II','III','IV']:
        u=z[z.group==group]
        rows.append([db,category,group,len(z),len(u),u.share_pct.sum(),u.environment_hit.sum(),
                     *[sum(u.top_site==s) for s in sites]])
screen=pd.DataFrame(rows,columns=['layer','category','group','eligible','n','share_pct','env_hits',*sites])

# Expressions may include alternatives. Use existing community rule calls, never an AND of all IDs.
rules=read(data/'source_data/operational_rules.tsv')
states=read(art/'component_evidence.tsv')
assert len(rules)==90 and len(states)==270 and set(rules.rule_id)==set(states.rule_id)
assert not states.duplicated(['rule_id','locality']).any()
assert (states[['met','not_met','unknown']].sum(axis=1)==states.locality.map(m.locality.value_counts())).all()
markers=read(art/'markers.tsv')
extra={'Opu':['K05845','K05846','K05847'],'Gnt':['K06155','K06156'],'SusD':['K21572'],
       'CcoNOQP':['K00404','K00405','K00406','K00407'],'CydAB':['K00425','K00426'],
       'Carnitine_related':['K00624','K17735'],'Betaine_transport':['K02000','K03762','K02168'],
       'Sorbose_PTS_BD':['K02813','K02815']}
sets=[('rule',r.rule_id,sorted(set(re.findall(r'K\d{5}',r.expression)))) for r in rules.itertuples()]
sets += [('panel',r.panel,r.KO.split(';')) for r in markers.itertuples()]
sets += [('example',k,v) for k,v in extra.items()]
detail=[]
ko=f[f.layer=='KO'].set_index('id')
for kind,name,ids in sets:
    for ident in ids:
        detail.append([kind,name,ident])
detail=pd.DataFrame(detail,columns=['kind','set_id','id']).merge(ko.reset_index(),on='id',how='left',validate='m:1')
evidence=states.merge(rules[['rule_id','label','limit']],on='rule_id',validate='m:1')
for p,sha in used.items():
    assert digest(p)==sha, p
assert {p.name:s for p,s in used.items() if p.name!='features.tsv'}==cfg
out.mkdir(parents=True,exist_ok=False)
for name,frame in [('catalogue',f),('cells',pd.concat(cell_tables)),('site_summary',summary),('vertical',pd.concat(vertical)),('categories',screen),
                   ('environment',linked.drop(columns='name')),('components',detail),
                   ('evidence',evidence),('panels',markers)]:
    write(frame,name)
manifest=dict(inputs={p.name:s for p,s in used.items()},script=digest(Path(__file__)),
              outputs={p.name:digest(p) for p in sorted(out.glob('*.tsv'))},
              python=platform.python_version(),pandas=pd.__version__,numpy=np.__version__)
(out/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
