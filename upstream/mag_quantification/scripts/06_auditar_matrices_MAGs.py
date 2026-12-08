#!/usr/bin/env python3
"""Independent read-only audit of the extracted 05 archive; no bundled code is executed.
Usage: python 06_auditar_matrices_MAGs.py INPUT_RUN OUTPUT_DIR
Dependencies: Python >=3.10, numpy, pandas. Output directory must not exist.
"""
import sys, json, hashlib, re, shutil
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(sys.argv[1]).resolve()
OUT = Path(sys.argv[2]).resolve()
OUT.mkdir(parents=True, exist_ok=False)
CHECKS = []

def check(name, ok, detail=''):
    CHECKS.append(dict(check=name, status='PASS' if bool(ok) else 'FAIL', detail=str(detail)))
    if not ok:
        pd.DataFrame(CHECKS).to_csv(OUT/'06_controles.tsv', sep='\t', index=False)
        raise ValueError(f'{name}: {detail}')

def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1024*1024), b''): h.update(b)
    return h.hexdigest()

def js(path): return json.loads(Path(path).read_text())
def tab(path): return pd.read_csv(path, sep='\t', keep_default_na=False)
def numeric_equal(a, b):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    return a.shape == b.shape and np.allclose(a, b, rtol=1e-10, atol=1e-10, equal_nan=False)
def save(df, name): df.to_csv(OUT/name, sep='\t', index=False)
def description(x):
    x = pd.Series(x, dtype=float)
    return dict(mean=float(x.mean()), median=float(x.median()), min=float(x.min()), max=float(x.max()))

# Integrity and canonical inputs, checked independently from the runtime assertions.
listed = set()
for line in (ROOT/'SHA256SUMS.txt').read_text().splitlines():
    digest, rel = line.split('  ', 1)
    p = ROOT/rel
    check('sha256/'+rel, p.is_relative_to(ROOT) and p.is_file() and sha(p)==digest)
    listed.add(rel)
actual = {str(p.relative_to(ROOT)) for p in ROOT.rglob('*') if p.is_file()}
check('manifest_complete', actual == listed | {'SHA256SUMS.txt'})
config, summary = js(ROOT/'insumos/config.json'), js(ROOT/'05_resumen.json')
check('run_completed', summary['status']=='COMPLETED' and summary['matrix_complete'])
for rel, digest in config['bundle_sha256'].items():
    check('input_checksum/'+rel, sha(ROOT/'insumos'/rel)==digest)
meta = pd.read_csv(ROOT/'tablas/05_metadata_51.csv', keep_default_na=False)
reads = tab(ROOT/'insumos/lecturas_51.tsv').set_index('sample_id')
tax = tab(ROOT/'tablas/05_taxonomia_representantes.tsv').set_index('representative_id')
manifest = tab(ROOT/'insumos/manifest_1540.tsv').set_index('mag_id')
samples = reads.index.tolist()
mags = sorted(manifest.index)
meta = meta.set_index('sample_id')
check('metadata_checksum', sha(ROOT/'tablas/05_metadata_51.csv') == config['metadata_sha256'])
check('sample_ids', len(samples)==51 and len(set(samples))==51 and set(samples)==set(meta.index))
check('complete_sample_set', summary['completed_samples']==samples and
      set(p.name for p in (ROOT/'muestras').iterdir() if p.is_dir())==set(samples))
check('canonical_matrix_ids', (meta.loc[samples,'sample_id_for_matrix']==samples).all())
check('representative_ids', len(mags)==1540 and len(set(mags))==1540 and
      tax.index.is_unique and set(tax.index)==set(mags) and tax.cluster_id.is_unique)
tax, manifest = tax.loc[mags], manifest.loc[mags]
check('cluster_ids', (tax.cluster_id==manifest.cluster_id).all())
check('reference_bp', int(manifest.length_bp.sum())==config['expected_reference_bp'])
check('fastp_read_pair_counts', np.array_equal(reads.expected_read_pairs*2, meta.loc[samples,'seq_filtered_reads']))
check('fastp_report_hashes', (reads.report_sha256==meta.loc[samples,'seq_fastp_report_sha256']).all())
check('input_file_sizes', np.array_equal(reads.bytes_R1+reads.bytes_R2, meta.loc[samples,'seq_filtered_files_bytes']))
for r in ['domain','phylum','class','order','family','genus','species']:
    parts = tax.representative_classification.str.split(';').str[['domain','phylum','class','order','family','genus','species'].index(r)]
    check('taxonomy_rank/'+r, (parts.str[3:]==tax[r]).all())

derived = {75:{}, 90:{}}
metrics, resources, state_rows, log_records, rounding = [], [], [], [], []
for sample in samples:
    base = ROOT/'muestras'/sample
    state = js(base/'05_sample_state.json')
    total = int(meta.loc[sample,'seq_filtered_reads'])
    b = state['bam_check']
    check(sample+'/state', state['status']=='COMPLETED' and state['sample_id']==sample and state['workflow_hash']==summary['workflow_hash'])
    check(sample+'/BAM_primary_counts', b['primary_records']==total==b['read1']+b['read2']==b['paired in sequencing'] and
          b['secondary']==0 and b['total']-b['secondary']-b['supplementary']==total and b['read1']==b['read2'])
    for rel,digest in state['table_sha256'].items(): check(sample+'/table_hash/'+rel,sha(base/rel)==digest)
    for mate,fp in zip(['R1','R2'],state['fastq_fingerprints']):
        check(sample+'/input_'+mate, fp['path']==reads.loc[sample,mate] and fp['bytes']==reads.loc[sample,'bytes_'+mate] and re.fullmatch('[a-f0-9]{64}',fp['sha256']) is not None)
    if state['origin']=='new_mapping':
        flags = js(base/f'logs/02_{sample}_flagstat.json')
        f = {k:flags['QC-passed reads'][k]+flags['QC-failed reads'][k] for k in ['total','secondary','supplementary','read1','read2','paired in sequencing']}
        check(sample+'/flagstat', all(b[k]==v for k,v in f.items()))
        checkpoint = js(base/'05_mapped_checkpoint.json')
        check(sample+'/checkpoint', all(checkpoint[k]==state[k] for k in ['workflow_hash','bam_stat','fastq_fingerprints']))
        commands = js(base/'logs/commands.json')
        check(sample+'/commands_success', len(commands)==8 and all(c['exit_code']==0 for c in commands))
        log_records += [dict(sample_id=sample,**c) for c in commands]
        maplog = (base/f'logs/01_{sample}_map.stderr.txt').read_text()
        read_n = sum(map(int,re.findall(r'\] mapped (\d+) sequences',maplog)))
        check(sample+'/minimap_reads_processed', read_n==total)
        for aln in [75,90]:
            c = next(c for c in commands if c['stage']==f'03_coverm_{aln}')
            argv = c['argv']
            expected_options = {'--min-read-percent-identity':'95','--min-read-aligned-percent':str(aln),
                                '--min-covered-fraction':'0','--contig-end-exclusion':'0'}
            check(sample+f'/coverm_options_{aln}', '--reference' not in argv and '--exclude-supplementary' in argv and
                  all(argv[argv.index(k)+1]==v for k,v in expected_options.items()))
        for p in (base/'logs').glob('*.resources.txt'):
            s = p.read_text(); m = re.search(r'Maximum resident set size \(kbytes\): (\d+)',s)
            if m: resources.append(dict(sample_id=sample, stage=p.name.replace('.resources.txt',''), max_RSS_GiB=int(m[1])/1024**2))
    else:
        check(sample+'/pilot_reuse', sample=='CC3_2' and state['origin']=='pilot_reused' and b==js(ROOT/'insumos/pilot_summary.json')['bam_check'])
    state_rows.append(dict(sample_id=sample, origin=state['origin'], bam_bytes=state['bam_stat']['bytes'], **b))
    for aln in [75,90]:
        raw = tab(base/f'tablas/05_coverm_95id_{aln}aln_raw.tsv')
        check(sample+f'/raw_ids_{aln}', raw.Genome.is_unique and set(raw.Genome)==set(mags)|{'unmapped'})
        # The column order follows the five explicitly requested CoverM methods.
        check(sample+f'/raw_header_{aln}', raw.columns.tolist()==['Genome']+[f'{sample}.sorted '+s for s in ['Read Count','Mean','Covered Bases','Length','Relative Abundance (%)']])
        raw = raw.set_index('Genome')
        unmapped = float(raw.loc['unmapped'].iloc[-1])
        d = raw.loc[mags].astype(float)
        d.columns = ['count','mean','covered_bases','reported_length','relative_abundance_pct']
        check(sample+f'/finite_nonnegative_{aln}', np.isfinite(d.values).all() and (d.values>=0).all())
        for k in ['count','covered_bases','reported_length']:
            check(sample+f'/integer_{k}_{aln}', (d[k]%1==0).all()); d[k]=d[k].astype('int64')
        d['length_bp'] = manifest.length_bp.values
        check(sample+f'/lengths_{aln}', ((d.reported_length==d.length_bp)|((d.reported_length==0)&(d['count']==0)&(d.covered_bases==0))).all())
        check(sample+f'/breadth_bound_{aln}', (d.covered_bases<=d.length_bp).all())
        check(sample+f'/zero_consistency_{aln}', (d.loc[d['count']==0,['mean','covered_bases','relative_abundance_pct']]==0).all().all())
        d['covered_fraction'] = d.covered_bases/d.length_bp
        d['read_fraction_of_input_pct'] = 100*d['count']/total
        for cut in [10,50]: d[f'detected_breadth{cut}']=((d['count']>0)&(d.covered_fraction>=cut/100)).astype(int)
        check(sample+f'/count_bound_{aln}', d['count'].sum()<=total)
        check(sample+f'/coverm_closure_{aln}', abs(d.relative_abundance_pct.sum()+unmapped-100)<0.001)
        expected_relative = d['mean']/d['mean'].sum()*100*d['count'].sum()/total
        check(sample+f'/coverm_normalization_{aln}', np.allclose(d.relative_abundance_pct,expected_relative,rtol=2e-5,atol=1e-7))
        check(sample+f'/unmapped_denominator_{aln}', abs(unmapped-(100-100*d['count'].sum()/total))<0.001)
        clean = tab(base/f'tablas/05_{sample}_MAGs_95id_{aln}aln.tsv').set_index('mag_id')
        check(sample+f'/sample_table_ids_{aln}', clean.index.is_unique and set(clean.index)==set(mags) and (clean.sample_id==sample).all())
        clean = clean.loc[mags]
        check(sample+f'/sample_table_values_{aln}', numeric_equal(clean[d.columns],d))
        taxfields={'cluster_id':'cluster_id','representative_origin_sample':'representative_sample_id',
                   'cluster_has_taxonomic_conflict':'assigned_rank_conflict_in_cluster','classification_representative':'representative_classification',
                   **{r:r for r in ['domain','phylum','class','order','family','genus','species']}}
        check(sample+f'/sample_taxonomy_{aln}',all(np.array_equal(clean[k].values,tax[v].values) for k,v in taxfields.items()))
        met = dict(sample_id=sample,aligned_percent=aln,identity_percent=95,individual_reads_input=total,read_pairs_input=total//2,
                   reads_passing=int(d['count'].sum()),coverm_unmapped_pct=unmapped,n_MAGs_any_read=int((d['count']>0).sum()),
                   read_recruitment_pct=100*int(d['count'].sum())/total)
        for cut in [10,50]:
            mask = d[f'detected_breadth{cut}']==1
            met[f'n_MAGs_breadth{cut}']=int(mask.sum())
            met[f'reads_breadth{cut}']=int(d.loc[mask,'count'].sum())
            met[f'coverm_pct_retained_breadth{cut}']=float(d.loc[mask,'relative_abundance_pct'].sum())
        check(sample+f'/state_metrics_{aln}',all(numeric_equal(met[k],v) for k,v in state['metrics'][str(aln)].items()))
        if state['origin']=='new_mapping':
            log = (base/f'logs/03_coverm_{aln}.stderr.txt').read_text()
            logged = re.search(r'found (\d+) reads mapped out of (\d+) total', log)
            check(sample+f'/coverm_log_{aln}',logged is not None and int(logged[2])==total and
                  '575286 were assigned to a genome and 0 were not' in log)
            # CoverM 0.6.1 ReadCountCalculator casts u64 to f32 (source line 806).
            # Integers >2**24 may be rounded. Do not rewrite or "correct" the raw table.
            large = d['count']>=2**24
            bound = float((np.spacing(d.loc[large,'count'].to_numpy(dtype=np.float32))/2).sum())
            difference = met['reads_passing']-int(logged[1])
            check(sample+f'/count_float32_bound_{aln}', abs(difference)<=bound, f'delta={difference}; bound={bound}')
            rounding.append(dict(sample_id=sample,aligned_percent=aln,sum_MAG_counts=met['reads_passing'],
                                 exact_total_in_log=int(logged[1]),difference=difference,float32_rounding_bound=bound,
                                 n_MAGs_at_precision_limit=int(large.sum())))
        metrics.append(met); derived[aln][sample]=d
    check(sample+'/filter_monotonicity', (derived[90][sample][['count','covered_bases']].values<=derived[75][sample][['count','covered_bases']].values).all())

qc = pd.DataFrame(metrics).sort_values(['aligned_percent','sample_id']).reset_index(drop=True)
oldqc = tab(ROOT/'tablas/05_resumen_muestra_filtro.tsv').sort_values(['aligned_percent','sample_id']).reset_index(drop=True)
check('cohort_metrics_ids', qc.sample_id.equals(oldqc.sample_id) and len(qc)==102)
check('cohort_metrics_values',numeric_equal(qc.drop(columns='sample_id'),oldqc[qc.columns].drop(columns='sample_id')))
matrix_checks = []
ranks = ['domain','phylum','class','order','family','genus','species']
labels = pd.DataFrame(index=mags)
lineage = pd.Series('',index=mags)
for rank,prefix in zip(ranks,'dpcofgs'):
    lineage = lineage+(';' if rank!='domain' else '')+prefix+'__'+tax[rank].replace('','unclassified')
    labels[rank]=lineage

def compare_matrix(path, expected, index_col, cluster=False):
    got=tab(path).set_index(index_col)
    check('matrix_ids/'+path.name,got.index.is_unique and set(got.index)==set(expected.index) and
          got.columns.tolist()==(['cluster_id'] if cluster else [])+samples)
    if cluster: check('matrix_clusters/'+path.name,np.array_equal(got.loc[mags,'cluster_id'],tax.cluster_id))
    got=got.loc[expected.index,samples]
    ok = np.array_equal(got.values,expected.values) if np.issubdtype(expected.values.dtype,np.integer) else numeric_equal(got,expected)
    check('matrix_values/'+str(path.relative_to(ROOT)),ok)
    matrix_checks.append(dict(file=str(path.relative_to(ROOT)),n_rows=len(got),n_samples=51,status='PASS',
                              max_absolute_error=float(np.abs(got.values-expected.values).max())))

matrices={}
for aln in [75,90]:
    mdir=ROOT/f'matrices/95id_{aln}aln'
    matrices[aln]={k:pd.DataFrame({s:derived[aln][s][k] for s in samples},index=mags) for k in
                   ['count','mean','covered_fraction','relative_abundance_pct','read_fraction_of_input_pct','detected_breadth10','detected_breadth50']}
    for metric,df in matrices[aln].items(): compare_matrix(mdir/f'05_MAG_{metric}.tsv',df,'mag_id',True)
    for cut,suffix in [(0,'sin_corte_breadth'),(.1,'breadth10'),(.5,'breadth50')]:
        mask=(matrices[aln]['count']>0)&(matrices[aln]['covered_fraction']>=cut)
        for rank in ranks:
            for metric,rawmetric in [('read_count','count'),('coverm_relative_abundance_pct_retained','relative_abundance_pct')]:
                expected=matrices[aln][rawmetric].where(mask,0).groupby(labels[rank]).sum()
                compare_matrix(mdir/f'05_{rank}_{metric}_{suffix}.tsv',expected,'taxon_path')
check('matrix_file_count',len(matrix_checks)==98 and len(list((ROOT/'matrices').rglob('*.tsv')))==98)

# Final tables retain the existing model and denominator; no new presence threshold is imposed.
q90=qc[qc.aligned_percent==90].set_index('sample_id').loc[samples]
q75=qc[qc.aligned_percent==75].set_index('sample_id').loc[samples]
sensitivity=pd.DataFrame({'sample_id':samples,'recruitment_pct_75':q75.read_recruitment_pct.values,
                         'recruitment_pct_90':q90.read_recruitment_pct.values,
                         'drop_percentage_points':(q75.read_recruitment_pct-q90.read_recruitment_pct).values,
                         'reads_removed':(q75.reads_passing-q90.reads_passing).values,
                         'removed_pct_of_recruited75':(100*(q75.reads_passing-q90.reads_passing)/q75.reads_passing).values})
prev=tax.reset_index().rename(columns={'representative_id':'mag_id'})
for cut in [10,50]: prev[f'n_samples_breadth{cut}']=matrices[90][f'detected_breadth{cut}'].sum(axis=1).values
prev['n_samples_any_read']=(matrices[90]['count']>0).sum(axis=1).values
prev['length_bp']=manifest.length_bp.values
prev['max_covered_fraction']=matrices[90]['covered_fraction'].max(axis=1).values
prev['total_individual_reads_51']=matrices[90]['count'].sum(axis=1).values
main=prev.merge(matrices[90]['count'].rename_axis('mag_id').reset_index(),on='mag_id',validate='one_to_one')
main.to_csv(OUT/'06_MAGs_taxonomia_conteos_95id_90aln.csv',index=False)
save(prev,'06_catalogo_taxonomia_prevalencia.tsv')
save(qc,'06_resumen_51_muestras_2_filtros.tsv')
save(sensitivity,'06_sensibilidad_75_vs_90.tsv')
save(pd.DataFrame(matrix_checks),'06_verificacion_98_matrices.tsv')
save(pd.DataFrame(state_rows),'06_evidencia_BAM_51.tsv')
save(pd.DataFrame(resources),'06_recursos_por_proceso.tsv')
save(pd.DataFrame(rounding),'06_precision_conteos_vs_log.tsv')
for metric in ['covered_fraction','relative_abundance_pct','read_fraction_of_input_pct','detected_breadth50']:
    df=prev[['mag_id','cluster_id']].merge(matrices[90][metric].rename_axis('mag_id').reset_index(),on='mag_id',validate='one_to_one')
    save(df,f'06_MAG_{metric}_95id_90aln.tsv')
masked=matrices[90]['count'].where(matrices[90]['detected_breadth50']==1,0)
save(prev[['mag_id','cluster_id']].merge(masked.rename_axis('mag_id').reset_index(),on='mag_id',validate='one_to_one'),
     '06_MAG_conteos_95id_90aln_breadth50.tsv')
shutil.copyfile(ROOT/'tablas/05_metadata_51.csv', OUT/'06_metadata_51.csv')
save(pd.DataFrame(CHECKS),'06_controles.tsv')
rank_summary=[]
for rank in ranks:
    assigned=tax[rank]!=''
    rank_summary.append(dict(rank=rank,n_representatives_assigned=int(assigned.sum()),
                             n_representatives_unassigned=int((~assigned).sum()),
                             n_full_lineage_groups=int(labels[rank].nunique()),
                             n_assigned_lineage_groups=int(labels.loc[assigned,rank].nunique())))
save(pd.DataFrame(rank_summary),'06_resolucion_taxonomica.tsv')
low=q90.sort_values('read_recruitment_pct').head(5)
report=dict(status='PASS_WITH_NOTES',n_checks=len(CHECKS),n_files_sha256=len(listed),n_samples=51,n_MAGs=1540,n_matrices=98,
            domains=tax.domain.value_counts().to_dict(),n_conflict_clusters=int(tax.assigned_rank_conflict_in_cluster.sum()),
            input_reads_total=int(q90.individual_reads_input.sum()),recruited_reads_total_90=int(q90.reads_passing.sum()),
            recruitment_pct_90=description(q90.read_recruitment_pct),recruitment_pct_75=description(q75.read_recruitment_pct),
            pooled_recruitment_pct_90=100*int(q90.reads_passing.sum())/int(q90.individual_reads_input.sum()),
            MAGs_per_sample_breadth50_90=description(q90.n_MAGs_breadth50),MAGs_per_sample_breadth10_90=description(q90.n_MAGs_breadth10),
            union_MAGs_breadth50_90=int((prev.n_samples_breadth50>0).sum()),union_MAGs_breadth10_90=int((prev.n_samples_breadth10>0).sum()),
            union_MAGs_anyread_90=int((prev.n_samples_any_read>0).sum()),
            ubiquitous_MAGs_breadth50_90=int((prev.n_samples_breadth50==51).sum()),
            mean_drop_percentage_points=float(sensitivity.drop_percentage_points.mean()),
            pooled_removed_pct_of_recruited75=100*int(sensitivity.reads_removed.sum())/int(q75.reads_passing.sum()),
            low_recruitment=low[['read_recruitment_pct','n_MAGs_breadth50']].reset_index().to_dict('records'),
            max_recruitment_sample=str(q90.read_recruitment_pct.idxmax()),
            BAM_bytes_total=sum(x['bam_bytes'] for x in state_rows),wall_seconds=summary['wall_seconds_this_invocation'],
            count_rounding_differences=[x for x in rounding if x['difference']!=0],
            limitations=['No BAM, FASTQ, reference FASTA or original fastp JSON bytes in the audit archive; counts are checked against recorded flagstat and canonical metadata.',
                         'CC3_2 reuses the previously validated pilot; this archive contains its tables and state, not its original command logs.',
                         'Representative taxonomy only; five cluster conflicts remain flagged. Breadth thresholds are operational, not experimentally validated presence.',
                         'No MAPQ minimum or proper-pair requirement. Kaiju reference taxonomy and paired-read counting require harmonization before comparison.',
                         'Four sample/filter tables have sums differing by 1-2 reads from their logs, consistent with the f32 cast of CoverM 0.6.1. Raw values are preserved.'])
(OUT/'06_resumen_auditoria.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
shutil.copyfile(Path(__file__),OUT/Path(__file__).name)
print(json.dumps(report,ensure_ascii=False,indent=2))
