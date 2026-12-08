#!/usr/bin/env python3
"""Cuantificación de las 51 muestras; reutiliza referencia/piloto y permite reanudar."""
import argparse
import csv
import datetime
import fcntl
import gzip
import importlib.util
import json
import os
from pathlib import Path
import re
import shutil
import signal
import sys
import tarfile
import time
import traceback


def load_core(out):
    spec = importlib.util.spec_from_file_location('pilot_core', out / 'insumos/pilot_core.py')
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def save_json(path, data):
    path = Path(path)
    tmp = path.with_name(path.name + '.tmp')
    tmp.write_text(json.dumps(data, ensure_ascii=False, indent=2) + '\n')
    os.replace(str(tmp), str(path))


def stat_record(path):
    s = Path(path).stat()
    return {'path': str(path), 'bytes': s.st_size, 'mtime_ns': s.st_mtime_ns}


def verify_stat(core, record):
    core.require(stat_record(record['path']) == {k: record[k] for k in ['path', 'bytes', 'mtime_ns']},
                 'Archivo cambió después de validación: ' + record['path'])


def sample_metrics(data, unmapped, total):
    result = {'individual_reads_input': total, 'read_pairs_input': total // 2,
              'reads_passing': sum(x['count'] for x in data.values()),
              'coverm_unmapped_pct': unmapped, 'n_MAGs_any_read': sum(x['count'] > 0 for x in data.values())}
    result['read_recruitment_pct'] = 100 * result['reads_passing'] / total
    for cutoff, name in [(0.1, 'breadth10'), (0.5, 'breadth50')]:
        selected = [x for x in data.values() if x['count'] > 0 and x['covered_fraction'] >= cutoff]
        result['n_MAGs_' + name] = len(selected)
        result['reads_' + name] = sum(x['count'] for x in selected)
        result['coverm_pct_retained_' + name] = sum(x['relative_abundance_pct'] for x in selected)
    return result


def read_results(core, root, lengths, total):
    results = {}
    for aligned in [75, 90]:
        results[aligned] = core.parse_coverm(root / ('tablas/05_coverm_95id_{}aln_raw.tsv'.format(aligned)), lengths, total)
    for mag in lengths:
        loose, strict = results[75][0][mag], results[90][0][mag]
        core.require(strict['count'] <= loose['count'] and strict['covered_bases'] <= loose['covered_bases'],
                     'Filtro 90 aumentó conteo o cobertura: ' + mag)
    return results


def write_sample_tables(core, root, results, taxonomy, sample):
    for aligned, (data, _) in results.items():
        table = []
        for mag in sorted(data):
            tax = taxonomy[mag]
            row = {'sample_id': sample, 'mag_id': mag, 'cluster_id': tax['cluster_id'],
                   'representative_origin_sample': tax['representative_sample_id'],
                   'cluster_has_taxonomic_conflict': tax['assigned_rank_conflict_in_cluster'],
                   'classification_representative': tax['representative_classification']}
            row.update({rank: tax[rank] for rank in core.RANKS})
            row.update(data[mag])
            table.append(row)
        core.write_tsv(root / ('tablas/05_{}_MAGs_95id_{}aln.tsv'.format(sample, aligned)), table)


def completed_state(core, sample_root, workflow_hash, lengths, expected_total):
    path = sample_root / '05_sample_state.json'
    if not path.is_file():
        return None
    state = json.loads(path.read_text())
    core.require(state['status'] == 'COMPLETED' and state['workflow_hash'] == workflow_hash,
                 'Punto de reanudación incompatible: ' + str(path))
    for record in state['fastq_fingerprints']:
        verify_stat(core, record)
    verify_stat(core, state['bam_stat'])
    core.require(Path(state['bam_stat']['path'] + '.bai').is_file(), 'Falta índice BAM del punto de reanudación')
    for relative, sha in state['table_sha256'].items():
        core.require(core.sha256(sample_root / relative) == sha, 'Tabla modificada: ' + str(sample_root / relative))
    read_results(core, sample_root, lengths, expected_total)
    return state


def preflight(core, out, config, workflow_hash):
    inputs = out / 'insumos'
    for name, sha in config['bundle_sha256'].items():
        core.require(core.sha256(inputs / name) == sha, 'Insumo alterado: ' + name)
    reads = core.rows(inputs / 'lecturas_51.tsv')
    with (inputs / 'metadata.csv').open(newline='') as handle:
        metadata = list(csv.DictReader(handle))
    samples = [r['sample_id'] for r in reads]
    core.require(len(samples) == len(set(samples)) == config['expected_samples'], 'Cohorte no única/completa')
    core.require(len(metadata) == len(samples) and {r['sample_id'] for r in metadata} == set(samples), 'Metadata y lecturas no coinciden')
    manifest = core.rows(inputs / 'manifest_1540.tsv')
    lengths = {r['mag_id']: int(r['length_bp']) for r in manifest}
    taxonomy = {r['representative_id']: r for r in core.rows(inputs / 'taxonomia_representantes.tsv')}
    core.require(len(manifest) == len(lengths) == len(taxonomy) == config['expected_representatives'], 'Catálogo no completo/único')
    core.require(set(lengths) == set(taxonomy), 'Catálogo y taxonomía no coinciden')
    core.require(sum(lengths.values()) == config['expected_reference_bp'], 'Longitud total incorrecta')
    ref = json.loads((inputs / 'reference_summary.json').read_text())
    core.require(ref['index_parts'] == 1, 'Se requiere el índice competitivo único del piloto')
    pilot_root = Path(config['pilot_root'])
    for relative, sha in config['pilot_evidence_sha256'].items():
        core.require(core.sha256(pilot_root / relative) == sha, 'Cambió evidencia del piloto: ' + relative)
    core.log('Verificando SHA-256 de referencia, índice y definición contig–MAG del piloto')
    definition = Path(ref['reference_fasta']).parent / 'genome_definition.tsv'
    for path, sha in [(Path(ref['reference_fasta']), ref['reference_sha256']),
                      (Path(ref['index']), ref['index_sha256']), (definition, ref['genome_definition_sha256'])]:
        core.require(core.sha256(path) == sha, 'Cambió la referencia congelada: ' + str(path))
    # Reuse the validated pilot BAM header (575,286 sequences in the real catalog).
    contigs = {}
    with (pilot_root / 'logs/03_CC3_2_header.sam').open() as handle:
        for line in handle:
            if line.startswith('@SQ\t'):
                row = dict(x.split(':', 1) for x in line.rstrip().split('\t')[1:])
                core.require(row['SN'] not in contigs, 'Contig repetido en el encabezado del piloto')
                contigs[row['SN']] = int(row['LN'])
    core.require(len(contigs) == ref['n_contigs'] and sum(contigs.values()) == sum(lengths.values()), 'Encabezado de referencia inconsistente')
    represented, genome_lengths = set(), {mag: 0 for mag in lengths}
    with definition.open() as handle:
        for line in handle:
            mag, contig = line.rstrip().split('\t')
            core.require(mag in lengths and contig in contigs and contig not in represented, 'Definición contig–MAG inválida')
            represented.add(contig)
            genome_lengths[mag] += contigs[contig]
    core.require(genome_lengths == lengths and represented == set(contigs), 'Longitudes por MAG inconsistentes')
    for row in reads:
        core.require(re.fullmatch(r'[A-Za-z0-9_]+', row['sample_id']) is not None, 'ID de muestra inválido')
        for mate in ['R1', 'R2']:
            path = Path(row[mate])
            core.require(path.is_file() and path.stat().st_size == int(row['bytes_' + mate]), 'FASTQ faltante/cambiado: ' + str(path))
        report = Path(row['R1']).parent.parent / 'fastp_reports' / (row['sample_id'] + '.fastp.json')
        core.require(core.sha256(report) == row['report_sha256'], 'Reporte fastp cambiado: ' + str(report))
        core.require(json.loads(report.read_text())['summary']['after_filtering']['total_reads'] == 2 * int(row['expected_read_pairs']),
                     'Conteo fastp distinto: ' + row['sample_id'])
    resource = core.resources(out)
    core.require(resource['available_cpus_effective'] >= 8, 'Menos de ocho CPU disponibles/asignadas')
    core.require(resource['available_ram_bytes_effective'] >= config['minimum_available_ram_gib'] * core.GIB, 'RAM disponible insuficiente')
    effective = dict(config)
    effective['mapper_threads'] = min(config['mapper_threads'], max(2, resource['available_cpus_effective'] - config['sort_threads'] - 3))
    effective['coverm_threads'] = min(config['coverm_threads'], resource['available_cpus_effective'])
    tools = {name: str(Path(config['tool_directory']) / name) for name in ['coverm', 'minimap2', 'samtools']}
    runner = core.Runner(out, tools, effective)
    for name, executable in tools.items():
        runner.run('version_' + name, [executable, '--version'])
        version = (out / ('logs/version_' + name + '.stdout.txt')).read_text(errors='replace').splitlines()[0].strip()
        core.require(version == config['versions'][name], 'Versión cambió: ' + name)
    pending = []
    for row in reads:
        state = completed_state(core, out / 'muestras' / row['sample_id'], workflow_hash, lengths, 2 * int(row['expected_read_pairs']))
        if state is None and row['sample_id'] != config['pilot_sample']:
            pending.append(row)
    pilot = next(r for r in reads if r['sample_id'] == config['pilot_sample'])
    pilot_summary = json.loads((inputs / 'pilot_summary.json').read_text())
    ratio = pilot_summary['bam_bytes'] / (int(pilot['bytes_R1']) + int(pilot['bytes_R2']))
    remaining_projection = ratio * sum(int(r['bytes_R1']) + int(r['bytes_R2']) for r in pending)
    required_free = remaining_projection * config['disk_safety_multiplier'] + config['disk_reserve_gib'] * core.GIB
    save_json(out / '05_plan_recursos.json', {'observed_resources': resource, 'pending_new_samples': len(pending),
              'bam_to_fastq_byte_ratio_from_pilot': ratio, 'projected_remaining_bam_bytes': remaining_projection,
              'required_free_bytes_with_margin': required_free,
              'note': 'Proyección a partir de una muestra; no es una garantía de consumo.'})
    core.require(resource['free_disk_bytes'] >= required_free, 'Disco libre insuficiente para conservar los BAM pendientes con el margen configurado')
    save_json(out / '05_parametros_efectivos.json', effective)
    return reads, lengths, taxonomy, ref, definition, contigs, tools, effective


def initialize_sample(root):
    for name in ['logs', 'tablas', 'bam', 'tmp']:
        (root / name).mkdir(parents=True, exist_ok=True)


def finalize_sample(core, root, sample, origin, bam, fingerprints, results, taxonomy, total, workflow_hash, bam_check):
    write_sample_tables(core, root, results, taxonomy, sample)
    state = {'status': 'COMPLETED', 'sample_id': sample, 'origin': origin, 'workflow_hash': workflow_hash,
             'bam_stat': stat_record(bam), 'fastq_fingerprints': fingerprints, 'bam_check': bam_check,
             'table_sha256': {str(p.relative_to(root)): core.sha256(p) for p in sorted((root / 'tablas').glob('*.tsv'))},
             'metrics': {str(a): sample_metrics(data, unmapped, total) for a, (data, unmapped) in results.items()}}
    save_json(root / '05_sample_state.json', state)
    return state


def import_pilot(core, out, row, config, lengths, taxonomy, workflow_hash):
    sample = row['sample_id']
    root = out / 'muestras' / sample
    initialize_sample(root)
    pilot = Path(config['pilot_root'])
    summary = json.loads((pilot / '04_resumen.json').read_text())
    core.require(summary['status'] == 'COMPLETED', 'El piloto no está completado')
    bam = Path(summary['bam'])
    core.require(bam.stat().st_size == summary['bam_bytes'] and Path(str(bam) + '.bai').is_file(), 'BAM del piloto faltante/cambiado')
    fingerprints = json.loads((pilot / '04_fastq_fingerprints.json').read_text())
    for f in fingerprints:
        verify_stat(core, f)
    for a in [75, 90]:
        shutil.copyfile(pilot / ('tablas/04_coverm_95id_{}aln_raw.tsv'.format(a)), root / ('tablas/05_coverm_95id_{}aln_raw.tsv'.format(a)))
    total = 2 * int(row['expected_read_pairs'])
    results = read_results(core, root, lengths, total)
    core.require(summary['bam_check']['primary_records'] == total, 'Denominador del piloto distinto')
    core.log('CC3_2: resultado validado reutilizado; no se repite el mapeo')
    return finalize_sample(core, root, sample, 'pilot_reused', bam, fingerprints, results, taxonomy, total, workflow_hash, summary['bam_check'])


def quantify_sample(core, out, row, config, lengths, taxonomy, reference, definition, contigs, tools, workflow_hash):
    sample = row['sample_id']
    root = out / 'muestras' / sample
    initialize_sample(root)
    total = 2 * int(row['expected_read_pairs'])
    runner = core.Runner(root, tools, config)
    command_file = root / 'logs/commands.json'
    if command_file.exists():
        runner.records = json.loads(command_file.read_text())
    resources = core.resources(root)
    core.require(resources['available_ram_bytes_effective'] >= config['minimum_available_ram_gib'] * core.GIB, 'RAM disponible insuficiente al iniciar ' + sample)
    core.require(resources['free_disk_bytes'] >= config['minimum_free_disk_gib'] * core.GIB, 'Disco libre insuficiente al iniciar ' + sample)
    save_json(root / '05_recursos_iniciales.json', resources)
    bam = root / 'bam' / (sample + '.sorted.bam')
    checkpoint = root / '05_mapped_checkpoint.json'
    if checkpoint.is_file():
        mapped = json.loads(checkpoint.read_text())
        core.require(mapped['workflow_hash'] == workflow_hash, 'Mapeo de otra configuración: ' + sample)
        verify_stat(core, mapped['bam_stat'])
        fingerprints = mapped['fastq_fingerprints']
        for f in fingerprints:
            verify_stat(core, f)
        core.log(sample + ': reanuda desde BAM mapeado; validará BAM y cuantificación')
    else:
        # These are incomplete sort fragments produced only by this sample/run.
        # The validated BAM, source reads and reference are never removed.
        for fragment in (root / 'tmp').glob('01_' + sample + '.*.bam'):
            fragment.unlink()
        with gzip.open(row['R1'], 'rt') as f1, gzip.open(row['R2'], 'rt') as f2:
            for _ in range(100):
                one, two = [f1.readline().rstrip() for _ in range(4)], [f2.readline().rstrip() for _ in range(4)]
                for read in [one, two]:
                    core.require(read[0].startswith('@') and read[2].startswith('+') and len(read[1]) == len(read[3]) > 0, 'FASTQ inválido: ' + sample)
                core.require(re.sub(r'/[12]$', '', one[0].split()[0]) == re.sub(r'/[12]$', '', two[0].split()[0]), 'Primeros 100 pares desincronizados: ' + sample)
        core.log(sample + ': registrando firmas de R1/R2')
        fingerprints = [core.fingerprint(row[m]) for m in ['R1', 'R2']]
        save_json(root / '05_fastq_fingerprints.json', fingerprints)
        runner.map_sort('01_' + sample, reference['index'], row['R1'], row['R2'], bam)
        for f in fingerprints:
            verify_stat(core, f)
        save_json(checkpoint, {'workflow_hash': workflow_hash, 'bam_stat': stat_record(bam), 'fastq_fingerprints': fingerprints})
    bam_check = runner.validate_bam('02_' + sample, bam, contigs, total)
    runner.run('02_bam_index', [tools['samtools'], 'index', '-@', str(config['sort_threads']), str(bam)])
    for aligned in [75, 90]:
        runner.quantify('03_coverm_' + str(aligned), bam, definition, aligned, root / ('tablas/05_coverm_95id_{}aln_raw.tsv'.format(aligned)))
    results = read_results(core, root, lengths, total)
    return finalize_sample(core, root, sample, 'new_mapping', bam, fingerprints, results, taxonomy, total, workflow_hash, bam_check)


def make_matrices(core, out, reads, lengths, taxonomy, states):
    """Zero = measured zero; absent/failed samples stop aggregation, never become zeros."""
    samples = [r['sample_id'] for r in reads]
    core.require(len(states) == len(samples) and set(states) == set(samples), 'No se genera matriz final con muestras faltantes')
    metrics = ['count', 'mean', 'covered_fraction', 'relative_abundance_pct', 'read_fraction_of_input_pct',
               'detected_breadth10', 'detected_breadth50']
    taxon_keys = {}
    for mag in sorted(lengths):
        lineage = []
        for rank, prefix in zip(core.RANKS, core.PREFIXES):
            lineage.append(prefix + '__' + (taxonomy[mag][rank] or 'unclassified'))
            taxon_keys[(mag, rank)] = ';'.join(lineage)
    cohort_qc = []
    for aligned in [75, 90]:
        quant = {}
        for row in reads:
            sample = row['sample_id']
            raw = out / 'muestras' / sample / ('tablas/05_coverm_95id_{}aln_raw.tsv'.format(aligned))
            data, unmapped = core.parse_coverm(raw, lengths, 2 * int(row['expected_read_pairs']))
            quant[sample] = data
            cohort_qc.append({'sample_id': sample, 'aligned_percent': aligned, 'identity_percent': 95,
                              **sample_metrics(data, unmapped, 2 * int(row['expected_read_pairs']))})
        matrix_dir = out / ('matrices/95id_{}aln'.format(aligned))
        matrix_dir.mkdir(parents=True, exist_ok=True)
        for metric in metrics:
            table = []
            for mag in sorted(lengths):
                row = {'mag_id': mag, 'cluster_id': taxonomy[mag]['cluster_id']}
                row.update({sample: quant[sample][mag][metric] for sample in samples})
                table.append(row)
            core.write_tsv(matrix_dir / ('05_MAG_' + metric + '.tsv'), table)
        for rank in core.RANKS:
            for cutoff, label in [(0, 'sin_corte_breadth'), (0.1, 'breadth10'), (0.5, 'breadth50')]:
                groups = {key: {sample: [0, 0.0] for sample in samples}
                          for (mag, r), key in taxon_keys.items() if r == rank}
                for mag in lengths:
                    key = taxon_keys[(mag, rank)]
                    for sample in samples:
                        values = quant[sample][mag]
                        if values['count'] > 0 and values['covered_fraction'] >= cutoff:
                            groups[key][sample][0] += values['count']
                            groups[key][sample][1] += values['relative_abundance_pct']
                for metric_index, metric in enumerate(['read_count', 'coverm_relative_abundance_pct_retained']):
                    table = [{'taxon_path': key, **{sample: groups[key][sample][metric_index] for sample in samples}}
                             for key in sorted(groups)]
                    core.write_tsv(matrix_dir / ('05_{}_{}_{}.tsv'.format(rank, metric, label)), table)
                for sample in samples:
                    expected = sum(x['count'] for x in quant[sample].values() if x['count'] > 0 and x['covered_fraction'] >= cutoff)
                    core.require(sum(x[sample][0] for x in groups.values()) == expected, 'Agregación taxonómica no conserva conteos')
    core.write_tsv(out / 'tablas/05_resumen_muestra_filtro.tsv', cohort_qc)
    core.write_tsv(out / 'tablas/05_taxonomia_representantes.tsv', [taxonomy[mag] for mag in sorted(taxonomy)])
    shutil.copyfile(out / 'insumos/metadata.csv', out / 'tablas/05_metadata_51.csv')
    return {'n_MAGs': len(lengths), 'n_samples': len(samples), 'filters': [75, 90], 'complete': True}


def make_archive(core, out):
    candidates = [p for p in out.iterdir() if p.is_file() and p.suffix in ['.py', '.json', '.md']]
    for folder in ['insumos', 'logs', 'tablas', 'matrices']:
        candidates.extend(p for p in (out / folder).rglob('*') if p.is_file() and p.suffix != '.pyc')
    for root in (out / 'muestras').iterdir():
        if not root.is_dir():
            continue
        candidates.extend(p for p in root.glob('*.json') if p.is_file())
        candidates.extend(p for p in (root / 'tablas').glob('*.tsv') if p.is_file())
        # BAM headers are validated but large and redundant across 51 samples.
        candidates.extend(p for p in (root / 'logs').glob('*') if p.is_file() and p.suffix != '.sam')
    candidates = sorted(set(candidates))
    sums = out / 'SHA256SUMS.txt'
    sums.write_text(''.join('{}  {}\n'.format(core.sha256(p), p.relative_to(out).as_posix()) for p in candidates))
    archive = out / 'revision_coverm_51.tar.gz'
    if archive.exists():
        previous = out / 'paquetes_previos'
        previous.mkdir(exist_ok=True)
        stamp = datetime.datetime.now().strftime('%Y%m%d_%H%M%S_%f')
        archive.rename(previous / ('revision_coverm_51_' + stamp + '.tar.gz'))
    with tarfile.open(archive, 'w:gz') as tar:
        for path in candidates + [sums]:
            tar.add(path, arcname=out.name + '/' + str(path.relative_to(out)), recursive=False)
    return archive


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', required=True)
    args = parser.parse_args()
    out = Path(args.out).resolve()
    for folder in ['logs', 'tmp', 'muestras', 'tablas', 'matrices']:
        (out / folder).mkdir(exist_ok=True)
    core = load_core(out)
    config = json.loads((out / 'insumos/config.json').read_text())
    workflow_hash = core.sha256(out / 'insumos/config.json') + ':' + core.sha256(Path(__file__))
    states, exit_code = {}, 1
    summary = {'status': 'RUNNING', 'n_samples_expected': config['expected_samples'], 'workflow_hash': workflow_hash,
               'pilot_sample_reused': config['pilot_sample'], 'completed_samples': [],
               'n_samples_completed': 0, 'matrix_complete': False}
    lock = open(out.parent.parent / 'Logs/05_cuantificar_MAGs.lock', 'a+')
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        core.log('Ya hay una ejecución 05 activa; esta invocación no modificará resultados ni estado.')
        lock.close()
        return 2
    start = time.monotonic()
    try:
        core.log('Inicio/reanudación de cuantificación de la cohorte; muestras secuenciales')
        reads, lengths, taxonomy, reference, definition, contigs, tools, effective = preflight(core, out, config, workflow_hash)
        # Import pilot first, then preserve canonical order for all final matrices.
        processing_order = sorted(reads, key=lambda r: r['sample_id'] != config['pilot_sample'])
        for position, row in enumerate(processing_order, 1):
            sample = row['sample_id']
            summary['current_sample'] = sample
            save_json(out / '05_estado.json', summary)
            core.log('[{}/{}] {}'.format(position, len(reads), sample))
            state = completed_state(core, out / 'muestras' / sample, workflow_hash, lengths, 2 * int(row['expected_read_pairs']))
            if state is not None:
                core.log(sample + ': completada y verificada previamente; se conserva')
            elif sample == config['pilot_sample']:
                state = import_pilot(core, out, row, config, lengths, taxonomy, workflow_hash)
            else:
                state = quantify_sample(core, out, row, effective, lengths, taxonomy, reference, definition, contigs, tools, workflow_hash)
            states[sample] = state
            summary['completed_samples'] = [r['sample_id'] for r in reads if r['sample_id'] in states]
            summary['n_samples_completed'] = len(states)
            summary['last_sample_metrics_95id_90aln'] = state['metrics']['90']
            save_json(out / '05_estado.json', summary)
            core.log('{} completa: {:.2f}% lecturas reclutadas (95/90); {} MAGs con fracción cubierta >=0.50'.format(
                sample, state['metrics']['90']['read_recruitment_pct'], state['metrics']['90']['n_MAGs_breadth50']))
        core.log('Construyendo matrices MAG × muestra y taxón × muestra')
        summary['matrix_dimensions'] = make_matrices(core, out, reads, lengths, taxonomy, states)
        summary.update({'status': 'COMPLETED', 'matrix_complete': True, 'current_sample': None})
        exit_code = 0
    except BaseException as exc:
        summary.update({'status': 'FAILED', 'error': str(exc), 'exception_type': type(exc).__name__})
        (out / 'logs/error_traceback.txt').write_text(traceback.format_exc())
        core.log('ERROR: ' + str(exc))
    finally:
        summary['wall_seconds_this_invocation'] = time.monotonic() - start
        save_json(out / '05_estado.json', summary)
        save_json(out / '05_resumen.json', summary)
        archive = make_archive(core, out)
        core.log('Archivo para revisar: ' + str(archive))
        core.log('ESTADO FINAL: ' + summary['status'])
        lock.close()
    return exit_code


if __name__ == '__main__':
    signal.signal(signal.SIGTERM, lambda *_: (_ for _ in ()).throw(KeyboardInterrupt('SIGTERM recibido')))
    sys.exit(main())
