"""Export Table 1 and every supplementary subtable from computed results only."""
import sys as _sys
from pathlib import Path as _Path
_repo = next(p for p in _Path(__file__).resolve().parents if (p/'workflow/lib').is_dir())
_sys.path[:0] = [str(_repo/'workflow/lib')] + [str(p) for p in (_repo/'workflow').iterdir() if p.is_dir()]
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from study_io import STAGES,SITES,verify_generated,write,dump,sha256
from community import reference_contrasts


def tables(run,complete=False):
    d=run/'source_data';verify_generated(d);dest=run/'tables';dest.mkdir(exist_ok=True)
    registry=[];missing=[]
    def read(name):return pd.read_csv(d/name,sep='\t')
    def emit(name,title,frame,sources):
        write(frame,dest/(name+'.tsv'))
        registry.append(dict(id=name,title=title,rows=len(frame),columns=list(frame.columns),sources=sources,file=name+'.tsv',sha256=sha256(dest/(name+'.tsv'))))
    m=read('sample_design.tsv');plots=m.drop_duplicates('profile_id')
    design=pd.crosstab(plots.locality,plots.restoration4).reindex(index=SITES,columns=STAGES)
    design['Plots']=design.sum(axis=1);design['Samples']=m.groupby('locality').size();design.loc['Total']=design.sum()
    emit('Table_1','Plot and sample allocation',design.reset_index(),['sample_design.tsv'])
    samples=m.pivot(index=['locality','profile_id','restoration4','year_res'],columns='depth_cm',values='sample_id').reset_index()
    emit('Table_S1','Canonical sample identities',samples,['sample_design.tsv'])
    med=read('environment_medians_and_directions.tsv')
    emit('Table_S2A','Environmental medians and paired directions',med[med.variable.isin(['salinity','pH','redox','ammoniacal_N','phosphate','sulfide'])],['field workbook'])
    raw=read('field_observations_171.tsv')
    refs=raw[raw.stage.eq('Conserved')&raw.depth_cm.eq(40)].groupby(['locality','site_id','matched_51'])[['salinity','redox']].median().reset_index()
    emit('Table_S2C','Conserved-reference field medians at 40 cm',refs,['field workbook'])
    for suffix,source,title in [('A','beta_panorama.tsv','Global community tests'),('B','beta_profundidad.tsv','Within-locality depth composition'),('C','hill_depth_tests.tsv','Hill q1 depth tests')]:
        emit('Table_S3'+suffix,title,read(source),[source])
    emit('Table_S4','Conserved-reference core coverage',read('functional_core_plot_mean_summary.tsv'),['complete KO/PFAM RPK matrices'])
    emit('Table_S5A','Five-cycle catalogue coverage',read('cobertura_ciclos.tsv'),['scope.tsv','eligibility.tsv'])
    emit('Table_S5B','Paired process summaries',read('procesos_y_quimica_pruebas.tsv').query('unidad=="log2_genetico"'),['five normalized KO matrices'])
    emit('Table_S5C','Process definitions and eligibility',read('procesos_elegibilidad.tsv').query('tipo=="genetico"'),['scope.tsv','eligibility.tsv','fixed process definitions in code'])
    markers=read('profundidad_437_sensibilidades.tsv')
    examples=['K00284','K15864','K11180','K00937','K01601']
    selected=markers.query('variant=="primary"').set_index('KO').loc[examples].reset_index()
    selected['interval_ratio_lower']=2**selected.IC_mediana_log2_inferior
    selected['interval_ratio_upper']=2**selected.IC_mediana_log2_superior
    support=markers.assign(supported=markers.p_Holm_437.lt(.05)).groupby('KO').supported.sum()
    selected['supported_variants']=selected.KO.map(support)
    selected['variants_evaluated']=markers.variant.nunique()
    emit('Table_S5D','Selected marker effects and sensitivities',selected,['five normalized KO matrices'])
    emit('Table_S6','Partial chemical covariation',read('chemical_covariation_summary.tsv'),['taxonomic and KO/PFAM matrices','field workbook'])
    # Two metrics × two exact contrasts, matching the four reported tests.
    views=read('valores_parcela_profundidad.tsv')
    proxy=views.groupby(['profile_id','depth_cm']).distancia_conservado.mean().reset_index().merge(m[['profile_id','depth_cm','sample_id','locality']],on=['profile_id','depth_cm'],validate='one_to_one')
    proxy=proxy.rename(columns={'sample_id':'muestra','depth_cm':'cm','distancia_conservado':'distancia'});proxy['matriz']='Panel437'
    meta=m.set_index('sample_id').sort_values(['locality','profile_id','depth_cm'])
    tests=reference_contrasts(proxy[['matriz','muestra','cm','distancia']],meta)
    alltests=pd.concat([read('global_reference_contrasts.tsv').query('layer=="KO"'),tests],ignore_index=True)
    emit('Table_S7A','Equal-locality reference contrasts',alltests,['beta_distancias.tsv','valores_parcela_profundidad.tsv'])
    dist=read('beta_distancias.tsv').query('matriz=="KO" and cm==40 and estadio!="Conserved"')
    c=read('convergencia_437_sensibilidades.tsv').query('variant=="primary"')
    local=[]
    for site,g in dist.groupby('sitio'):
        means=g.groupby('estadio').distancia.mean()
        effect=(means[STAGES[2]]+means[STAGES[3]]-means[STAGES[0]]-means[STAGES[1]])/2
        local.append(dict(locality=site,KO_distance_contrast=effect,markers_closer=int(c[site].lt(-1e-12).sum()),markers=len(c)))
    emit('Table_S7B','Local descriptive proximity',pd.DataFrame(local),['beta_distancias.tsv','convergencia_437_sensibilidades.tsv'])
    for suffix,source,title in [('A','environment_axes_definition.tsv','PCA axis loadings'),('B','environment_gene_discoveries.tsv','Gene discoveries'),('D','environment_gene_test_families.tsv','Complete multiplicity families'),('E','environment_selected_function_enrichment.tsv','Selected carbohydrate-related KO enrichments'),('F','environment_candidate_modules.tsv','Module enrichments and sensitivity')]:
        emit('Table_S8'+suffix,title,read(source),[source])
    sensitivities=read('environment_gene_sensitivity_counts.tsv').query('axis!="MHI_local"').groupby('family')[['n_q010','n_q005']].sum().reset_index()
    unique=json.loads((d/'environment_distinct_genes.json').read_text())
    sensitivities=pd.concat([sensitivities,pd.DataFrame([dict(family='distinct_genes_across_families',n_q010=unique['0.1'],n_q005=unique['0.05'])])],ignore_index=True)
    emit('Table_S8C','Threshold sensitivity',sensitivities,['complete gene model tables'])
    rules=json.loads((d/'deep_reference_rules.json').read_text())
    r=pd.DataFrame([dict(quantity='Rules evaluated',n=rules['total_rules']),dict(quantity='Conserved plots at 40 cm',n=int(plots.restoration4.eq('Conserved').sum())),dict(quantity='Rules met in all conserved plots',n=rules['conserved_met']),dict(quantity='Degraded plots at 40 cm',n=int(plots.restoration4.eq('Degraded').sum())),dict(quantity='Shared with all degraded plots',n=rules['shared_with_degraded'])])
    emit('Table_S9','Deep component-presence overlap',r,['operational_rules.tsv','KO counts and annotation patterns'])
    if (run/'environment620/results').is_dir() and (run/'functional_reference').is_dir():
        envfiles=list((run/'environment620/results').rglob('14_pruebas_KR_FDR18.csv'))
        if len(envfiles)!=1:raise ValueError('Expected a single environmental model run')
        emit('Table_S2B','Stage and depth interaction: Kenward–Roger/BH',pd.read_csv(envfiles[0]),['171 field measurements','620 mixed models'])
        tab=run/'functional_reference/602_composition_reference/tables'
        emit('Table_S3D','Functional preprocessing sensitivities',pd.read_csv(tab/'602_PERMANOVA_results.tsv',sep='\t'),['KO/PFAM RPK and fragment matrices'])
        emit('Table_S3D_dispersion','Functional stage dispersion',pd.read_csv(tab/'602_BETADISPER_results.tsv',sep='\t'),['KO/PFAM RPK and fragment matrices'])
    else:missing.extend(['Table_S2B: execute environmental R models','Table_S3D: execute functional R sensitivities and dispersion'])
    stage=d/'stage_tests_5_variants.tsv'
    if stage.exists():
        stage_results=read(stage.name)
        emit('Table_S7_stage_tests','Full stage/bootstrap families',stage_results,['five normalized matrices','99,999 Rademacher draws'])
        summary=stage_results.assign(supported=stage_results.p_holm.lt(.05)).groupby('variant',sort=False).agg(tests=('p','size'),supported=('supported','sum'),minimum_Holm_P=('p_holm','min')).reset_index()
        emit('Table_S7C','Stage-test sensitivity across quantifications',summary,['stage_tests_5_variants.tsv'])
    else:missing.append('Table_S7 stage/interaction claims: run the cycles section')
    calibration=read('MHI_calibration_design.tsv')
    conserved=calibration[calibration.restoration4.eq('Conserved')]
    axes=read('environment_axes_definition.tsv')
    definitions=pd.DataFrame([
        dict(measure='Environmental PC1 axes',calibration=f'{axes.axis.nunique()} blocks; {axes.variable.nunique()} variables; {len(m)} horizons in {len(plots)} plots',construction='Median imputation, mean/SD scaling and separate PCA for each block; signs anchored to named environmental loadings.',interpretation='Higher scores follow the loadings in Table S8A; they are not a universal restoration or health gradient.'),
        dict(measure='Mangrove Health Index (MHI)',calibration=f'{len(calibration)} horizons in {calibration.lat_block.nunique()} plots; {conserved.lat_block.nunique()} conserved plots',construction='Within-locality median/MAD scaling; Euclidean distance d to the conserved centroid; MHI = 1 - 2(d - d_min)/(d_max - d_min). Calibration retained when selecting the metagenomic cohort.',interpretation='+1 is the closest observed calibration distance and -1 the farthest within that locality. Zero is the midpoint of the distance range, not a biological threshold. Depths are pooled.'),
        dict(measure='Microbial reference proximity',calibration=f'{len(plots)} metagenomic plots; {plots.restoration4.eq("Conserved").sum()} conserved plots; {m.depth_cm.nunique()} paired depths',construction='Aitchison distance to the conserved sample of the same locality and depth. Figure 5 subtracts the local degraded-to-conserved distance.',interpretation='Lower distance means greater compositional resemblance. A negative Figure 5 contrast means closer than the degraded baseline, not equivalence or complete recovery.')
    ])
    emit('Table_S10','Index definitions, calibration and ecological interpretation',definitions,['environment_axes_definition.tsv','MHI_calibration_design.tsv','sample_design.tsv'])
    status='PASS' if not missing else 'INCOMPLETE'
    dump(dict(status=status,tables=registry,uncomputed=missing),dest/'table_manifest.json')
    if complete and missing:raise RuntimeError('; '.join(missing))
    print(f'{len(registry)} numerical table sections; status={status}',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--run',type=Path,required=True);p.add_argument('--require-complete',action='store_true');a=p.parse_args();tables(a.run.resolve(),a.require_complete)
