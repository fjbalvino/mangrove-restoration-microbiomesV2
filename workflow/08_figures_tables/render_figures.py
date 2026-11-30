"""Draw manuscript figures from numerical analysis outputs."""
import sys as _sys
from pathlib import Path as _Path
_repo = next(p for p in _Path(__file__).resolve().parents if (p/'workflow/lib').is_dir())
_sys.path[:0] = [str(_repo/'workflow/lib')] + [str(p) for p in (_repo/'workflow').iterdir() if p.is_dir()]
from pathlib import Path
import json, hashlib, sys, argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.spatial.distance import pdist, squareform

from study_io import verify_generated, dump, sha256
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--run',type=Path,required=True,help='Completed numerical output')
parser.add_argument('--figures',nargs='+',default=['all'],help='Figure names or all')
args=parser.parse_args()
ROOT=args.run.resolve();DATA=ROOT/'source_data';FIG=ROOT/'figures'
verify_generated(DATA)
FIG.mkdir(exist_ok=True)
meta=pd.read_csv(DATA/'sample_design.tsv',sep='\t').set_index('sample_id')
SITES=['Carmen','Cozumel','Tuxpan']
STAGES=['Degraded','Early restoration','Intermediate restoration','Advanced restoration','Conserved']
SHORT=['Degraded','Early','Intermediate','Advanced','Conserved']
COL={'Carmen':'#087f8c','Cozumel':'#d56b29','Tuxpan':'#6b51a3'}
DC={5:'#c08b20',20:'#138d84',40:'#283f73'}
CYC=['C','N','S','P','CH4_C1']; CLAB=['Carbon','Nitrogen','Sulfur','Phosphorus','Methane / C1']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.labelsize':8,
 'axes.titlesize':9,'xtick.labelsize':7.5,'ytick.labelsize':7.5,
 'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none'})

def save(fig,name):
    fig.savefig(FIG/f'{name}.png',dpi=600,bbox_inches='tight',facecolor='white',metadata={'Software':None})
    fig.savefig(FIG/f'{name}.pdf',bbox_inches='tight',facecolor='white',metadata={'Creator':None,'Producer':None,'CreationDate':None})
    plt.close(fig)
def title(ax,letter,text):ax.set_title(f'{letter}  {text}',loc='left',fontweight='bold',pad=8)
def frames(ax):ax.grid(axis='y',alpha=.15,lw=.5);ax.set_axisbelow(True)


requested=set(args.figures)
valid={'Figure_5_reference_proximity', 'Figure_2_structure_and_core', 'Figure_S8_process_details', 'Figure_1_environment', 'Figure_S7_quantification_sensitivity', 'Figure_4_vertical_reorganization', 'Figure_3_environmental_functions', 'Figure_S6_diversity_and_depth'}
if requested=={'all'}:requested=valid
if not requested<=valid:raise ValueError('Unknown figure name')

if 'Figure_1_environment' in requested:
    env=pd.read_csv(DATA/'environment_51_plot_depth_means.tsv',sep='\t').set_index('sample_id').loc[meta.index]
    # Figure 1: paired profiles; dissolved pools are divided by the cohort median.
    fig,axes=plt.subplots(2,3,figsize=(7.1,5.9))
    env_fields=[('salinity','Salinity','Practical salinity'),('pH','pH','pH'),('redox','Redox potential','Redox potential (mV)'),('ammoniacal_N','Ammoniacal nitrogen','Value / cohort median'),('phosphate','Phosphate','Value / cohort median'),('sulfide','Sulfide','Value / cohort median')]
    envsummary={}
    for i,(var,name,ylab) in enumerate(env_fields):
     ax=axes.flat[i]; scaled=env[var]/env[var].median() if i>=3 else env[var]
     for site in SITES:
      g=env[env.locality==site]
      for plot,h in g.groupby('site_id'):
       h=h.sort_values('depth_cm'); ax.plot(h.depth_cm,scaled.loc[h.index],color=COL[site],alpha=.25,lw=.65)
      med=pd.DataFrame({'depth':g.depth_cm,'value':scaled.loc[g.index]}).groupby('depth').value.median()
      ax.plot(med.index,med.values,'o-',color=COL[site],ms=4,lw=1.8,label=site)
     wide=env.pivot(index='site_id',columns='depth_cm',values=var)
     delta=wide[40]-wide[5]
     envsummary[var]={'increase':int((delta>0).sum()),'decrease':int((delta<0).sum()),'median_5':float(wide[5].median()),'median_20':float(wide[20].median()),'median_40':float(wide[40].median())}
     ax.set_xticks([5,20,40]);ax.set_xlabel('Nominal depth (cm)');ax.set_ylabel(ylab)
     title(ax,chr(65+i),name);frames(ax)
    fig.legend([Line2D([],[],color=COL[s],marker='o',lw=1.6,ms=4) for s in SITES],SITES,loc='upper center',ncol=3,frameon=False)
    fig.subplots_adjust(left=.10,right=.98,bottom=.10,top=.89,wspace=.45,hspace=.62)
    save(fig,'Figure_1_environment')
    

if 'Figure_2_structure_and_core' in requested:
    coords=pd.read_csv(DATA/'ordination_coordinates.tsv',sep='\t')
    cord={};fractions={}
    for layer in ['Taxonomy','KO','PFAM']:
        z=coords[coords.layer==layer].set_index('sample_id').loc[meta.index]
        cord[layer]=z[['PCo1','PCo2']].to_numpy()
        fractions[layer]=z[['fraction_PCo1','fraction_PCo2']].iloc[0].to_numpy()
    coremeans=pd.read_csv(DATA/'functional_core_plot_mean_summary.tsv',sep='\t').set_index(['locality','restoration4'])
    # Figure 2 integrates complete-community structure and retained repertoire.
    fig,axs=plt.subplots(2,2,figsize=(7.1,6.3),gridspec_kw={'height_ratios':[1,1.05]})
    for ax,layer,letter in zip(axs[0],['Taxonomy','KO'],['A','B']):
     pts=cord[layer][:,:2]
     for site in SITES:
      for depth,marker in [(5,'o'),(20,'s'),(40,'^')]:
       ix=(meta.locality==site)&(meta.depth_cm==depth)
       ax.scatter(*pts[ix].T,s=22,marker=marker,color=COL[site],edgecolors='white',lw=.35,zorder=3)
     for plot,g in meta.groupby('plot'):
      ix=meta.index.get_indexer(g.sort_values('depth_cm').index)
      ax.plot(*pts[ix].T,lw=.55,color=COL[g.locality.iloc[0]],alpha=.3,zorder=1)
     title(ax,letter,'Taxonomic composition' if layer=='Taxonomy' else 'Functional composition (KO)')
     ax.set_xlabel(f'PCo1 ({100*fractions[layer][0]:.1f}%)');ax.set_ylabel(f'PCo2 ({100*fractions[layer][1]:.1f}%)')
     ax.axhline(0,lw=.4,color='.85');ax.axvline(0,lw=.4,color='.85')
    beta=pd.read_csv(DATA/'beta_panorama.tsv',sep='\t')
    ax=axs[1,0]; labels=['Locality','Stage','Depth'];factors=['Sitio','Condición','Profundidad']
    grid=np.array([[beta.query('matriz==@l and factor==@f').iloc[0].R2_parcial for f in factors] for l in ['Taxonomía','KO','PFAM']])
    ax.imshow(grid,cmap='Blues',vmin=0,vmax=.32,aspect='auto')
    for y,l in enumerate(['Taxonomía','KO','PFAM']):
     for x,f in enumerate(factors):
      row=beta.query('matriz==@l and factor==@f').iloc[0]
      ptxt=f'{row.p_Holm:.4f}' if row.p_Holm<.01 else f'{row.p_Holm:.3f}'
      ax.text(x,y,f'{row.R2_parcial:.3f}\nP={ptxt}',ha='center',va='center',fontsize=7.8,color='white' if row.R2_parcial>.22 else '#222')
    ax.set_xticks(range(3),labels);ax.set_yticks(range(3),['Taxonomy','KO','PFAM']);title(ax,'C','Conditional variation and adjusted tests')
    ax.tick_params(length=0);ax.spines[:].set_visible(False)
    ax=axs[1,1]
    grid=np.array([[coremeans.loc[(s,t),'KO'] for t in STAGES] for s in SITES])
    ax.imshow(grid,cmap='YlGnBu',vmin=95,vmax=100,aspect='auto')
    for y in range(3):
     for x in range(5):ax.text(x,y,f'{grid[y,x]:.1f}',ha='center',va='center',fontsize=7.8,color='white' if grid[y,x]>98.8 else '#222')
    ax.set_xticks(range(5),['D','E','I','A','C']);ax.set_yticks(range(3),SITES);ax.tick_params(length=0);ax.spines[:].set_visible(False)
    title(ax,'D','Reference KO repertoire retained (%)')
    ax.set_xlabel('Restoration stage; conserved = 100% by definition')
    handles=[Line2D([],[],marker='o',ls='',color=COL[s],label=s,ms=4) for s in SITES]+[Line2D([],[],marker=m,ls='',color='.35',label=f'{d} cm',ms=4) for d,m in [(5,'o'),(20,'s'),(40,'^')]]
    fig.legend(handles=handles,loc='upper center',ncol=6,frameon=False,handletextpad=.3,columnspacing=1)
    fig.subplots_adjust(left=.11,right=.98,top=.88,bottom=.10,wspace=.4,hspace=.68)
    save(fig,'Figure_2_structure_and_core')
    

if 'Figure_S8_process_details' in requested:
    # Figure 3: full unique panel followed by compact process summaries.
    depth=pd.read_csv(DATA/'profundidad_437_sensibilidades.tsv',sep='\t')
    primary=depth.query('variant=="primary"').copy(); assert len(primary)==437
    depthcycle=pd.read_csv(DATA/'depth_by_cycle.tsv',sep='\t').query('variant=="primary"').copy()
    coverage=pd.read_csv(DATA/'cobertura_ciclos.tsv',sep='\t').set_index('ciclo')
    proc=pd.read_csv(DATA/'procesos_y_quimica_pruebas.tsv',sep='\t')
    proc=proc[proc.unidad=='log2_genetico'].copy()
    assert len(proc)==17
    labels={'rbcL':'rbcL · carbon fixation','aclAB':'AclAB · citrate cleavage','Pta_AckA':'Pta–AckA · acetyl-CoA / acetate','CoxLMS':'CoxLMS · carbon monoxide oxidation',
     'nrfA':'nrfA · nitrite reduction to ammonium','nirBD':'NirBD · nitrite reduction','ureABC':'UreABC · urea hydrolysis','cynS':'cynS · cyanate conversion',
     'AprAB':'AprAB · APS transformations','DsrAB':'DsrAB · sulfite transformations','Sqr':'Sqr · sulfide oxidation','SoxAXBYZ':'SoxAXBYZ · sulfur oxidation',
     'PstSCAB':'PstSCAB · phosphate uptake','PhoA':'PhoA · phosphomonoester hydrolysis','PhoD':'PhoD · organic phosphorus hydrolysis','PPX':'PPX · polyphosphate hydrolysis','Hps_Phi':'Hps–Phi · formaldehyde assimilation'}
    fig=plt.figure(figsize=(7.1,8.0));gs=fig.add_gridspec(2,2,height_ratios=[1,1.9],width_ratios=[1,1.1],hspace=.45,wspace=.35)
    ax=fig.add_subplot(gs[0,0]);yy=np.arange(5)
    left=np.zeros(5)
    for field,color,name in [('evaluados','#087f8c','Positive in all 51'),('no_elegibles_con_fila','#d6a74a','Available; not eligible'),('sin_fila','#dadada','No matrix row')]:
     vals=coverage.loc[CYC,field].values
     ax.barh(yy,vals,left=left,height=.65,color=color,label=name);left+=vals
     for y,v in enumerate(vals):
      if v>=26:ax.text(left[y]-v/2,y,str(v),va='center',ha='center',fontsize=7,color='white' if field=='evaluados' else '#222')
    ax.set_yticks(yy,CLAB);ax.invert_yaxis();ax.set_xlabel('Catalogued orthologues');title(ax,'A','Panel coverage')
    ax.legend(loc='upper center',bbox_to_anchor=(.5,-.28),frameon=False,fontsize=6.7,ncol=1)
    ax=fig.add_subplot(gs[0,1]);rng=np.random.default_rng(28)
    for i,cy in enumerate(CYC):
     d=depthcycle[depthcycle.cycle==cy]; assert len(d)==coverage.loc[cy,'evaluados']; sig=d.p_Holm_437<.05
     jitter=rng.uniform(-.24,.24,len(d));ax.scatter(d.mediana_log2,i+jitter,s=7,c=np.where(sig,'#166e72','#c6c6c6'),alpha=.8,lw=0)
     ax.plot([d.mediana_log2.median()]*2,[i-.29,i+.29],color='#222',lw=1.4)
    ax.axvline(0,color='#555',ls='--',lw=.7);ax.set_yticks(range(5),[f'{a} ({coverage.loc[c,"evaluados"]})' for a,c in zip(CLAB,CYC)]);ax.invert_yaxis()
    ax.set_xlabel('Median log₂(40 / 5 cm)');title(ax,'B','All eligible markers')
    ax.text(.98,-.31,'Teal: Holm P < 0.05 across 437 unique KOs\nGrey: other estimates; black: cycle median',transform=ax.transAxes,ha='right',va='top',fontsize=6.8)
    ax=fig.add_subplot(gs[1,:]); ys=[]; names=[]; ticks=[]; rownum=0
    for cy,cyname in zip(CYC,CLAB):
     d=proc[proc.cycle==cy]
     for _,r in d.iterrows():
      y=rownum;rownum+=1
      ax.plot([r.IC_mediana_log2_inferior,r.IC_mediana_log2_superior],[y,y],color=COL['Carmen'],lw=1.1)
      ax.scatter(r.mediana_log2,y,color=COL['Carmen'],s=22,zorder=3)
      names.append(labels[r.proceso]);ticks.append(y)
      ax.text(1.15,y,f'{r.razon_mediana:.2f}    {int(r.disminuyen)}/17',ha='left',va='center',fontsize=7.2)
     if cy!='CH4_C1':
      ax.axhline(rownum-.5,color='.88',lw=.6);rownum+=.7
    ax.axvline(0,color='#555',ls='--',lw=.7);ax.set_yticks(ticks,names);ax.invert_yaxis();ax.set_xlim(-4.4,2.3)
    ax.set_xticks([-4,-3,-2,-1,0,1]);ax.set_xlabel('Median log₂(40 / 5 cm), with pointwise 95.1% interval')
    title(ax,'C','Selected process summaries across all five panels')
    ax.text(1.15,-1.15,'Ratio   Lower at 40 cm',fontsize=7.2,ha='left',va='center')
    fig.subplots_adjust(left=.34,right=.98,bottom=.07,top=.94)
    # Top-left needs more horizontal room than the process-label margin permits.
    pos=fig.axes[0].get_position();fig.axes[0].set_position([.13,pos.y0,.34,pos.height])
    pos=fig.axes[1].get_position();fig.axes[1].set_position([.64,pos.y0,.33,pos.height])
    save(fig,'Figure_S8_process_details')
    

if 'Figure_5_reference_proximity' in requested:
    distance_table = pd.read_csv(DATA/'beta_distancias.tsv', sep='\t')
    dist = distance_table.query('matriz=="KO" and estadio!="Conserved"').copy()
    baseline = dist.loc[dist.estadio.eq('Degraded'), ['sitio', 'cm', 'distancia']]
    baseline = baseline.rename(columns={'distancia': 'degraded_to_conserved_distance'})
    dist = dist.merge(baseline, on=['sitio', 'cm'], validate='many_to_one')
    dist['delta'] = dist.distancia-dist.degraded_to_conserved_distance
    if len(dist) != len(distance_table.query('matriz=="KO" and estadio!="Conserved"')):
        raise ValueError('Missing locality-depth degraded baseline')
    if not np.isfinite(dist[['distancia', 'degraded_to_conserved_distance', 'delta']]).all().all():
        raise ValueError('Non-finite reference contrast')
    dist.to_csv(FIG/'Figure_5_plot_contrasts.tsv', sep='\t', index=False)

    # The upper guide is an unscaled conceptual drawing, not numerical input,
    # an estimated trajectory, or a quantitative prediction for any stage.
    # Keep its drawing coordinates separate from all observed data and exports.
    fig = plt.figure(figsize=(7.4, 7.6))
    fig.text(.13, .980, 'Expected profile', fontsize=10, fontweight='bold', va='top')
    fig.text(.13, .953, 'Progressive convergence (conceptual)', fontsize=8.8, va='top')
    guide = fig.add_axes([.13, .800, .31, .124])
    guide.set_axis_off()
    guide.plot([.08, .96], [.82, .82], transform=guide.transAxes,
               color='#777777', lw=.7, ls='--')
    guide.text(.02, .82, '0', transform=guide.transAxes, ha='right', va='center', fontsize=8.5)
    schematic_x = [.10, .36, .62, .88]
    schematic_y = [.82, .61, .36, .16]
    guide.plot(schematic_x, schematic_y, transform=guide.transAxes,
               color='#244B70', ls=(0, (4, 2)), lw=1.6)
    guide.annotate('', xy=(.88, .16), xytext=(.79, .23), xycoords='axes fraction',
                   arrowprops={'arrowstyle': '->', 'color': '#244B70', 'lw': 1.3})
    for x, label in zip(schematic_x, ['D', 'E', 'I', 'A']):
        guide.text(x, -.03, label, transform=guide.transAxes, ha='center', va='top', fontsize=8.5)
    fig.text(.13, .764, 'Direction only; no predicted magnitudes', fontsize=8.2, va='top')
    fig.text(.53, .980, 'Meaning of the observed contrasts', fontsize=10,
             fontweight='bold', va='top')
    for y, label in [(.936, 'Above 0: farther from conserved'),
                     (.901, '0: same distance as degraded'),
                     (.866, 'Below 0: closer to conserved')]:
        fig.text(.53, y, label, fontsize=9, va='top')
    fig.text(.53, .819, 'Below 0 does not mean full recovery.', fontsize=8.5, va='top')

    fig.text(.13, .724, 'Observed plot contrasts', fontsize=10, fontweight='bold', va='top')
    grid = fig.add_gridspec(3, 3, left=.13, right=.98, bottom=.12, top=.674,
                           wspace=.23, hspace=.40)
    axes = np.empty((3, 3), dtype=object)
    for i, depthval in enumerate([5, 20, 40]):
        for j, site in enumerate(SITES):
            ax = fig.add_subplot(grid[i, j])
            axes[i, j] = ax
            g = dist[(dist.cm==depthval)&(dist.sitio==site)].copy()
            for k, stage in enumerate(STAGES[:-1]):
                h = g[g.estadio==stage]
                if h.empty:
                    raise ValueError(f'Missing stage in {site}, {depthval} cm: {stage}')
                xx = k+np.linspace(-.07, .07, len(h)) if len(h)>1 else [k]
                ax.scatter(xx, h.delta, s=30, color=COL[site], edgecolor='white', lw=.5, zorder=3)
                ax.plot([k-.14, k+.14], [h.delta.mean()]*2, color='#222', lw=1.1)
            ax.axhspan(-48, 0, color='#eaf2f1')
            ax.axhline(0, color='#666', ls='--', lw=.7)
            ax.set_title(f'{chr(65+i*3+j)}  {site} · {depthval} cm', loc='left',
                         fontsize=9.5, fontweight='bold', pad=6)
            ax.set_xticks(range(4), ['D', 'E', 'I', 'A'])
            ax.tick_params(labelsize=8.5)
            ax.set_ylim(-48, 38)
            ax.set_yticks([-40, -20, 0, 20])
            if j>0:
                ax.tick_params(labelleft=False)
            if i<2:
                ax.tick_params(labelbottom=False)
    fig.text(.025, .395, 'Difference from degraded baseline\n(Aitchison distance units)',
             rotation=90, ha='center', va='center', fontsize=9.3)
    handles = [Line2D([], [], marker='o', ls='', color='#555555', markersize=4.5,
                      label='Individual plot'),
               Line2D([], [], color='#222222', lw=1.1, label='Stage mean'),
               Line2D([], [], color='#666666', lw=.7, ls='--', label='Degraded baseline')]
    fig.legend(handles=handles, loc='center', bbox_to_anchor=(.55, .067),
               ncol=3, frameon=False, fontsize=8.5, handlelength=1.6, columnspacing=1.4)
    fig.text(.55, .024, 'D = Degraded; E = Early; I = Intermediate; A = Advanced',
             ha='center', va='bottom', fontsize=8.5)

    contrast = pd.read_csv(DATA/'global_reference_contrasts.tsv', sep='\t')
    contrast = contrast.query('layer=="KO" and contrast=="depth40"')
    if len(contrast) != 1:
        raise ValueError('Expected one KO depth-40 reference test')
    result = contrast.iloc[0]
    caption = (
        'Figure 5. Functional proximity to local conserved references varies among stages and depths. '
        'The upper dashed profile shows the expected direction under progressive convergence; it is conceptual, '
        'with no predicted magnitudes or fitted stage values. '
        'A–I, each point is a plot’s KO Aitchison distance to its depth-matched conserved reference minus '
        'the corresponding degraded-to-conserved distance. Zero therefore represents the degraded baseline. '
        'Negative values (shading) indicate closer proximity to conserved; positive values indicate greater distance. '
        'Short black bars show stage means. Rows show 5, 20 and 40 cm; columns show Carmen, Cozumel and Tuxpan. '
        'There is one plot per locality-stage cell except intermediate restoration in Carmen and Cozumel (two each). '
        'D, degraded; E, early; I, intermediate; A, advanced. '
        f'At 40 cm, the equal-locality intermediate/advanced versus degraded/early contrast was {result.effect:.2f} '
        f'distance units (exact two-sided P = {result.p:.3f}; {int(result.assignments):,} whole-profile assignments). '
        'These spatial contrasts do not establish a temporal recovery trajectory. Proximity is conditional on '
        'one conserved plot per locality and does not demonstrate equivalence to conserved conditions.'
    )
    (FIG/'Figure_5_caption.txt').write_text(caption+'\n')
    save(fig, 'Figure_5_reference_proximity')
    

if 'Figure_S6_diversity_and_depth' in requested:
    # Supplementary 1: diversity and within-locality composition effect sizes.
    hill=pd.read_csv(DATA/'hill_sample_values.tsv',sep='\t');hstats=pd.read_csv(DATA/'hill_depth_tests.tsv',sep='\t')
    fig,axes=plt.subplots(2,3,figsize=(7.1,5.2))
    for j,layer in enumerate(['Taxonomía','KO','PFAM']):
     ax=axes[0,j]
     for site in SITES:
      g=hill[hill.locality==site]
      for plot,q in g.groupby('lat_block'):
       q=q.sort_values('depth_cm');ax.plot(q.depth_cm,q[layer],lw=.6,color=COL[site],alpha=.23)
      med=g.groupby('depth_cm')[layer].median();ax.plot(med.index,med,'o-',lw=1.5,ms=3,color=COL[site])
     ax.set_xticks([5,20,40]);ax.set_xlabel('Nominal depth (cm)');ax.set_ylabel('Hill diversity (q = 1)');title(ax,chr(65+j),'Taxonomy' if j==0 else layer)
     ax=axes[1,j];s=pd.read_csv(DATA/'beta_profundidad.tsv',sep='\t').query('matriz==@layer').set_index('sitio')
     ax.barh(range(3),s.loc[SITES,'R2_parcial'],color=[COL[x] for x in SITES],height=.55)
     for i,site in enumerate(SITES):ax.text(.02,i,f'P = {s.loc[site,"p_Holm"]:.4f}',va='center',color='white',fontsize=6.4)
     ax.set_yticks(range(3),SITES);ax.invert_yaxis();ax.set_xlim(0,.55);ax.set_xlabel('Within-plot depth R²');title(ax,chr(68+j),'Composition by depth')
    fig.subplots_adjust(left=.13,right=.98,top=.94,bottom=.1,wspace=.5,hspace=.6);save(fig,'Figure_S6_diversity_and_depth')
    

if 'Figure_S7_quantification_sensitivity' in requested:
    depth=pd.read_csv(DATA/'profundidad_437_sensibilidades.tsv',sep='\t')
    # Supplementary 2: reference-gene/assignment sensitivity, fixed marker selection.
    selected=['K01601','K00284','K15864','K11180','K00937','K08093','K08094']
    names=['rbcL','gltS','nirS-like','dsrA','ppk1','hps','phi'];variants=['primary','fractional','reference56','both_mates','supported_fractional']
    assert set(variants)==set(depth.variant)
    fig,ax=plt.subplots(figsize=(7.1,3.8));grid=np.array([[depth.query('KO==@ko and variant==@v').iloc[0].razon_mediana for v in variants] for ko in selected])
    ax.imshow(np.log2(grid),cmap='BrBG',vmin=-2,vmax=2,aspect='auto')
    for y,ko in enumerate(selected):
     for x,v in enumerate(variants):
      r=depth.query('KO==@ko and variant==@v').iloc[0];ax.text(x,y,f'{r.razon_mediana:.2f}'+('*' if r.p_Holm_437<.05 else ''),ha='center',va='center',fontsize=9,color='white' if abs(np.log2(r.razon_mediana))>1.3 else '#222')
    ax.set_yticks(range(7),[f'{a} ({b})' for a,b in zip(names,selected)])
    ax.set_xticks(range(5),['Primary','Fractional','56 references','Both mates','Broader consensus'],rotation=15,ha='right');ax.tick_params(length=0);ax.spines[:].set_visible(False)
    ax.set_title('Paired 40/5 cm ratios across quantification alternatives',fontweight='bold',pad=12)
    fig.subplots_adjust(left=.25,right=.98,top=.87,bottom=.28);save(fig,'Figure_S7_quantification_sensitivity')
    
    
    
    

if 'Figure_3_environmental_functions' in requested:
    # Figure 3: computed associations and ORA; examples are fixed by KO ID.
    disc=pd.read_csv(DATA/'environment_gene_discoveries.tsv',sep='\t')
    disc=disc[disc.predictor!='MHI'].copy()
    fun=pd.read_csv(DATA/'environment_selected_function_enrichment.tsv',sep='\t')
    fig=plt.figure(figsize=(7.1,3.6))
    gs=fig.add_gridspec(1,2,width_ratios=[1.25,1],wspace=.85)
    ax=fig.add_subplot(gs[0,0])
    labs=['Vegetation\nlandscape','Surface-water\nsignal','Vegetation\nmoisture (NDMI)','Physicochemistry','Nutrients\nand sulfide']
    ax.barh(range(5),disc.common_q10,color='#0072b2',height=.65)
    for i,v in enumerate(disc.common_q10):ax.text(v+420,i,f'{v:,}',va='center',fontsize=7.8)
    ax.set_yticks(range(5),labs);ax.invert_yaxis();ax.set_xlim(0,25100)
    ax.set_xticks([0,10000,20000],['0','10,000','20,000']);ax.set_xlabel('Common-slope associations')
    title(ax,'A','Habitat gradients')
    families=pd.read_csv(DATA/'environment_gene_test_families.tsv',sep='\t')
    family_n=int(families.query('group=="environment" and family=="common"').iloc[0].tests)
    ax.text(0,-.26,f'Five axes: one {family_n:,}-test BH family\nCandidate threshold q ≤ 0.10',transform=ax.transAxes,fontsize=7,va='top')
    ax=fig.add_subplot(gs[0,1])
    ax.axvline(1,color='#777',ls='--',lw=.8)
    for i,r in fun.reset_index(drop=True).iterrows():
     ax.plot([1,r.fold_enrichment],[i,i],color='#0072b2',lw=2)
     ax.scatter(r.fold_enrichment,i,s=45,color='#0072b2',zorder=3)
     ax.text(r.fold_enrichment+.09,i,f'{r.fold_enrichment:.2f}',va='center',fontsize=8)
    ax.set_yticks(range(3),['Starch\nbinding','Sugar transport\nbinding','Cellulose\nhydrolysis']);ax.invert_yaxis();ax.set_xlim(.75,3.5);ax.set_ylim(2.7,-.7)
    ax.set_xticks([1,2,3]);ax.set_xlabel('Fold enrichment')
    title(ax,'B','Carbon acquisition')
    ax.text(0,-.26,'Selected annotations among negative\nNDMI associations; enrichment q ≤ 0.10',transform=ax.transAxes,fontsize=7,va='top')
    fig.subplots_adjust(left=.18,right=.98,top=.88,bottom=.27)
    save(fig,'Figure_3_environmental_functions')
    

if 'Figure_4_vertical_reorganization' in requested:
    env = pd.read_csv(DATA/'environment_51_plot_depth_means.tsv', sep='\t').set_index('sample_id').loc[meta.index]
    primary = pd.read_csv(DATA/'profundidad_437_sensibilidades.tsv', sep='\t').query('variant=="primary"')
    depthcycle = pd.read_csv(DATA/'depth_by_cycle.tsv', sep='\t').query('variant=="primary"')
    normalized = pd.read_csv(DATA/'primary_normalized.tsv', sep='\t', index_col=0)
    n_plots = meta.profile_id.nunique()
    n_markers = primary.KO.nunique()
    lower_color, higher_color = '#007F5F', '#D18122'

    # Direction has the same color in both panels. Marker fill encodes the
    # multiplicity-adjusted test in A; B counts paired plots, not effect size.
    fig = plt.figure(figsize=(7.3, 6.65))
    ax = fig.add_axes([.335, .585, .64, .285])
    fig.text(.035, .972, 'A  Depth contrasts in biogeochemical gene representation',
             fontsize=10.2, fontweight='bold', va='top')
    fig.text(.335, .925, f'Each point = one KO; median across {n_plots} paired plots',
             fontsize=9, va='top')
    rng = np.random.default_rng(28)
    cycle_labels = []
    for i, (cycle, label) in enumerate(zip(CYC, CLAB)):
        d = depthcycle[depthcycle.cycle.eq(cycle)].copy()
        if not d.KO.is_unique:
            raise ValueError('Duplicate KO within a cycle')
        cycle_labels.append(f'{label} ({len(d)} KOs)')
        values = d.mediana_log2.to_numpy()
        supported = d.p_Holm_437.lt(.05).to_numpy()
        colors = np.where(values < 0, lower_color, higher_color)
        yy = i + rng.uniform(-.23, .23, len(d))
        ax.scatter(values[~supported], yy[~supported], s=13, facecolors='none',
                   edgecolors=colors[~supported], linewidths=.55, alpha=.38, zorder=2)
        ax.scatter(values[supported], yy[supported], s=20, c=colors[supported],
                   edgecolors='white', linewidths=.25, zorder=3)
        median = np.median(values)
        ax.plot([median, median], [i-.30, i+.30], color='#222222', lw=1.8, zorder=4)
    ax.axvline(0, color='#555555', ls='--', lw=.8, zorder=1)
    ax.set_yticks(range(len(CYC)), cycle_labels)
    ax.tick_params(labelsize=9)
    ax.set_ylim(len(CYC)-.5, -.55)
    ax.set_xlim(-3.3, 2.15)
    ax.set_xticks([-3, -2, -1, 0, 1, 2], ['0.125', '0.25', '0.5', '1', '2', '4'])
    ax.set_xlabel('Median 40 / 5 cm ratio (logarithmic scale)\n0.5 = half as much; 1 = equal; 2 = twice as much',
                  fontsize=9, labelpad=7)
    ax.text(.20, 1.045, 'Lower at 40 cm', color=lower_color, transform=ax.transAxes,
            ha='center', fontsize=9)
    ax.text(.81, 1.045, 'Higher at 40 cm', color=higher_color, transform=ax.transAxes,
            ha='center', fontsize=9)
    handles = [
        Line2D([], [], marker='o', ls='', color='#444444', markersize=4,
               label='Holm P < 0.05'),
        Line2D([], [], marker='o', ls='', markeredgecolor='#777777', markerfacecolor='none',
               markersize=4, label='Holm P ≥ 0.05'),
        Line2D([], [], marker='|', ls='', color='#222222', markeredgewidth=1.8,
               markersize=9, label='Cycle median')]
    fig.legend(handles=handles, loc='center', bbox_to_anchor=(.655, .463),
               ncol=3, frameon=False, fontsize=9, handletextpad=.35, columnspacing=.85)

    rows, paired_records = [], []
    selections = [
        ('K00284', 'N assimilation marker', 'ammoniacal_N', 'Ammoniacal N concentration'),
        ('K11180', 'S transformation marker', 'sulfide', 'Sulfide concentration'),
        ('K00937', 'P storage marker', 'phosphate', 'Phosphate concentration')]
    for ko, label, chemistry, chemistry_label in selections:
        gene_values = meta[['profile_id', 'depth_cm']].copy()
        gene_values['value'] = normalized.loc[ko, gene_values.index]
        gene_wide = gene_values.pivot(index='profile_id', columns='depth_cm', values='value')
        gene_delta = np.log2(gene_wide[40]/gene_wide[5])
        chemical_wide = env.pivot(index='site_id', columns='depth_cm', values=chemistry)
        chemical_delta = chemical_wide[40]-chemical_wide[5]
        for name, kind, source, wide, delta, tolerance in [
            (label, 'Genetic marker', ko, gene_wide, gene_delta, 1e-12),
            (chemistry_label, 'Measured concentration', chemistry, chemical_wide, chemical_delta, 0)]:
            if len(wide) != n_plots or not np.isfinite(wide[[5, 40]]).all().all():
                raise ValueError('Incomplete paired values for '+source)
            lower = int(delta.lt(-tolerance).sum())
            higher = int(delta.gt(tolerance).sum())
            ties = n_plots-lower-higher
            rows.append(dict(label=name, kind=kind, lower=lower, higher=higher,
                             ties=ties, n_plots=n_plots, source=source))
            paired_records.extend(dict(source=source, kind=kind, plot=plot,
                 value_5=float(wide.loc[plot, 5]), value_40=float(wide.loc[plot, 40]),
                 direction='lower' if value < -tolerance else 'higher' if value > tolerance else 'equal')
                 for plot, value in delta.items())
        summary = primary.set_index('KO').loc[ko]
        if rows[-2]['lower'] != int(summary.disminuyen) or rows[-2]['higher'] != int(summary.aumentan):
            raise ValueError('Paired marker counts disagree with the numerical analysis')

    fig.text(.035, .411, 'B  Plots with lower or higher values at 40 cm',
             fontsize=10.2, fontweight='bold', va='top')
    fig.text(.335, .370, f'Each row compares the same {n_plots} plots at 40 and 5 cm',
             fontsize=9, va='top')
    ax = fig.add_axes([.335, .095, .64, .225])
    positions = [0, 1, 2.45, 3.45, 4.90, 5.90]
    for y, row in zip(positions, rows):
        ax.barh(y, -row['lower'], color=lower_color, height=.64)
        ax.barh(y, row['higher'], color=higher_color, height=.64)
        ax.text(-row['lower']-.55, y, str(row['lower']), ha='right', va='center', fontsize=9)
        ax.text(row['higher']+.55, y, str(row['higher']), ha='left', va='center', fontsize=9)
    for y in [1.725, 4.175]:
        ax.axhline(y, color='#dddddd', lw=.6, zorder=0)
    ax.axvline(0, color='#666666', lw=.75)
    ax.set_yticks(positions, [r['label'] for r in rows], fontsize=9)
    ax.tick_params(labelsize=9)
    ax.set_ylim(6.55, -.65)
    ax.set_xlim(-n_plots-3, n_plots+3)
    ax.set_xticks([-n_plots, -10, 0, 10, n_plots], [str(n_plots), '10', '0', '10', str(n_plots)])
    ax.set_xlabel(f'Number of plots (out of {n_plots})', fontsize=9, labelpad=6)
    ax.text(.25, 1.055, 'Lower at 40 cm', color=lower_color, transform=ax.transAxes,
            ha='center', fontsize=9)
    ax.text(.75, 1.055, 'Higher at 40 cm', color=higher_color, transform=ax.transAxes,
            ha='center', fontsize=9)
    ties_total = sum(r['ties'] for r in rows)
    ties_note = ('No ties occurred in B. ' if ties_total == 0 else
                 f'Ties are omitted from B ({ties_total} paired comparisons). ')

    pd.DataFrame(rows).to_csv(FIG/'vertical_direction_examples.tsv', sep='\t', index=False)
    pd.DataFrame(paired_records).to_csv(FIG/'Figure_4_plot_directions.tsv', sep='\t', index=False)
    caption = (
        'Figure 4. Vertical gene representation and dissolved nutrient pools. '
        f'A, each point represents one KEGG orthologue (KO): its median 40/5 cm ratio across {n_plots} paired plots. '
        'Ratios below 1 indicate lower reference-normalized representation at 40 cm; ratios above 1 indicate higher representation. '
        f'Filled points have Holm P < 0.05 across {n_markers} unique KOs; open points have Holm P ≥ 0.05. '
        'Black ticks mark cycle medians. KOs can belong to multiple cycles. '
        f'B, bars count plots with lower (left, green) or higher (right, orange) values at 40 cm than at 5 cm, out of {n_plots}. '
        'Colors encode direction in both panels. Row labels distinguish genetic markers from measured concentrations; chemical values are matched plot–horizon means. '
        + ties_note +
        'Marker identities, specificity and quantification sensitivities are in Supplementary Table S5 and Figure S2; cycle coverage is in Figure S3. '
        'These are paired depth contrasts, not temporal changes or process rates; adjacent rows do not establish a causal gene–solute relationship.'
    )
    (FIG/'Figure_4_caption.txt').write_text(caption+'\n')
    chemical_counts = '; '.join(f"{row['label']}: {row['lower']} lower, {row['higher']} higher" for row in rows[1::2])
    alt = (
        'Alt text: A shows per-marker depth ratios; green is lower at 40 cm and orange is higher. '
        'Filled points have statistical support after Holm correction. B counts paired plots, '
        f'with lower representation of each selected genetic marker in all {n_plots} plots. '
        + chemical_counts + '.'
    )
    (FIG/'Figure_4_alt_text.txt').write_text(alt+'\n')
    save(fig, 'Figure_4_vertical_reorganization')

print("Figures written:", ", ".join(sorted(requested)), "in", FIG)
