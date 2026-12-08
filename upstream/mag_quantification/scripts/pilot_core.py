#!/usr/bin/env python3
"""Piloto real CC3_2: referencia global_v2, minimap2 y CoverM; solo stdlib."""
import argparse
import csv
import datetime
import fcntl
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import random
import re
import shlex
import shutil
import signal
import subprocess
import sys
import tarfile
import time
import traceback

RANKS = ['domain', 'phylum', 'class', 'order', 'family', 'genus', 'species']
PREFIXES = ['d', 'p', 'c', 'o', 'f', 'g', 's']
GIB = 1024 ** 3


def log(message):
    print('[{}] {}'.format(datetime.datetime.now().astimezone().isoformat(timespec='seconds'), message), flush=True)


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as handle:
        for block in iter(lambda: handle.read(4 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def rows(path):
    with open(path, newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def write_tsv(path, data, fields=None):
    with open(path, 'w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields or list(data[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(data)


def write_json(path, obj):
    Path(path).write_text(json.dumps(obj, ensure_ascii=False, indent=2) + '\n')


def fingerprint(path):
    st = Path(path).stat()
    return {'path': str(path), 'bytes': st.st_size, 'mtime_ns': st.st_mtime_ns,
            'sha256': sha256(path)}


def fasta_records(path):
    name, seq = None, []
    with open(path) as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith('>'):
                if name is not None:
                    require(seq, 'Contig sin secuencia: ' + name)
                    yield name, ''.join(seq).upper()
                require(line[1:].strip(), 'Encabezado FASTA vacío: ' + str(path))
                name, seq = line[1:].split()[0], []
            else:
                require(name is not None, 'Secuencia sin encabezado: ' + str(path))
                require(re.fullmatch('[ACGTRYSWKMBDHVNacgtryswkmbdhvn]+', line) is not None,
                        'Caracteres no IUPAC en ' + str(path))
                seq.append(line)
    require(name is not None and seq, 'FASTA vacío o último contig vacío: ' + str(path))
    yield name, ''.join(seq).upper()


def freeze_reference(reps, destination, progress=True):
    """Headers globally unique; sequence length and source hashes preserved."""
    destination.mkdir(parents=True, exist_ok=True)
    ref = destination / 'catalogo_1540.fna'
    definition = destination / 'genome_definition.tsv'
    manifest, contigs, total = [], {}, 0
    with ref.open('w') as fasta, definition.open('w') as definition_out, \
            (destination / 'contig_correspondence.tsv').open('w') as names:
        names.write('mag_id\toriginal_contig_id\treference_contig_id\tlength_bp\n')
        for i, row in enumerate(sorted(reps, key=lambda x: x['genome']), 1):
            path = Path(row['fasta_path'])
            mag = Path(row['genome']).stem
            require(re.fullmatch(r'[A-Za-z0-9_.-]+', mag) is not None, 'ID no admitido: ' + mag)
            before = path.stat()
            require(before.st_size == int(row['bytes']), 'Cambió el tamaño del FASTA: ' + str(path))
            file_hash = sha256(path)
            length, n_contigs, sequence_hashes = 0, 0, []
            for number, (original, seq) in enumerate(fasta_records(path), 1):
                new = '{}|{:07d}'.format(mag, number)
                require(new not in contigs, 'Contig duplicado: ' + new)
                contigs[new] = len(seq)
                fasta.write('>' + new + '\n')
                for offset in range(0, len(seq), 80):
                    fasta.write(seq[offset:offset + 80] + '\n')
                definition_out.write(mag + '\t' + new + '\n')
                names.write('{}\t{}\t{}\t{}\n'.format(mag, original, new, len(seq)))
                length += len(seq)
                n_contigs += 1
                sequence_hashes.append(hashlib.sha256(seq.encode('ascii')).hexdigest())
            after = path.stat()
            require((before.st_size, before.st_mtime_ns) == (after.st_size, after.st_mtime_ns),
                    'FASTA modificado durante lectura: ' + str(path))
            require(length == int(row['length_bp']), 'Longitud distinta de Bdb: ' + mag)
            total += length
            manifest.append({'mag_id': mag, 'cluster_id': row['cluster_id'], 'source_fasta': str(path),
                             'source_sha256': file_hash, 'length_bp': length, 'n_contigs': n_contigs,
                             'sequence_multiset_sha256': hashlib.sha256(('\n'.join(sorted(sequence_hashes)) + '\n').encode()).hexdigest()})
            if progress and (i % 100 == 0 or i == len(reps)):
                log('Referencia: {}/{} MAGs, {:,} bases'.format(i, len(reps), total))
    write_tsv(destination / 'manifest_1540.tsv', manifest)
    write_json(destination / 'reference_summary.json', {
        'reference_fasta': str(ref), 'reference_sha256': sha256(ref),
        'genome_definition_sha256': sha256(definition), 'n_genomes': len(manifest),
        'n_contigs': len(contigs), 'total_bp': total,
        'source_files_preserved': True})
    return ref, definition, contigs, {x['mag_id']: x['length_bp'] for x in manifest}


def parse_coverm(path, lengths, expected_total):
    data = rows(path)
    require(data, 'Tabla CoverM vacía: ' + str(path))
    headers = list(data[0])
    require(headers[0].lower() == 'genome', 'Primera columna CoverM inesperada')
    suffixes = {'count': (' read count', ' count'), 'mean': (' mean',),
                'covered_bases': (' covered bases',), 'reported_length': (' length',),
                'relative_abundance_pct': (' relative abundance (%)',)}
    columns = {}
    for metric, alternatives in suffixes.items():
        matches = [h for h in headers[1:] if any(h.lower().endswith(s) for s in alternatives)]
        require(len(matches) == 1, 'Columna no inequívoca {}: {}'.format(metric, headers))
        columns[metric] = matches[0]
    result, unmapped = {}, None
    for row in data:
        mag = row[headers[0]]
        if mag == 'unmapped':
            require(unmapped is None, 'Fila unmapped duplicada')
            unmapped = float(row[columns['relative_abundance_pct']])
            require(math.isfinite(unmapped) and 0 <= unmapped <= 100.001, 'unmapped fuera de rango')
            continue
        require(mag in lengths and mag not in result, 'MAG desconocido/duplicado en CoverM: ' + mag)
        values = {k: float(row[v]) for k, v in columns.items()}
        require(all(math.isfinite(v) and v >= 0 for v in values.values()), 'Valores inválidos en ' + mag)
        for field in ['count', 'covered_bases', 'reported_length']:
            require(values[field].is_integer(), 'Valor no entero {} {}'.format(mag, field))
            values[field] = int(values[field])
        require(values['reported_length'] == lengths[mag] or
                (values['reported_length'] == 0 and values['count'] == 0 and values['covered_bases'] == 0),
                'Longitud CoverM no coincide: ' + mag)
        require(values['covered_bases'] <= lengths[mag], 'Cobertura mayor que el genoma: ' + mag)
        require(values['relative_abundance_pct'] <= 100.001, 'Porcentaje >100: ' + mag)
        if values['count'] == 0:
            require(values['covered_bases'] == 0 and values['mean'] == 0 and values['relative_abundance_pct'] == 0,
                    'MAG sin lecturas con cobertura positiva: ' + mag)
        values['length_bp'] = lengths[mag]
        values['covered_fraction'] = values['covered_bases'] / lengths[mag]
        values['read_fraction_of_input_pct'] = 100.0 * values['count'] / expected_total
        values['detected_breadth10'] = int(values['count'] > 0 and values['covered_fraction'] >= 0.10)
        values['detected_breadth50'] = int(values['count'] > 0 and values['covered_fraction'] >= 0.50)
        result[mag] = values
    require(set(result) == set(lengths), 'CoverM no devolvió exactamente todos los MAGs, incluidos ceros')
    require(sum(x['count'] for x in result.values()) <= expected_total, 'Conteo CoverM supera lecturas de entrada')
    require(unmapped is not None, 'Falta fila unmapped; no eliminar lecturas sin mapeo del BAM')
    relative_sum = unmapped + sum(x['relative_abundance_pct'] for x in result.values())
    require(abs(relative_sum - 100) < 0.05, 'Porcentajes CoverM no suman 100: {}'.format(relative_sum))
    return result, unmapped


class Runner:
    def __init__(self, out, tools, config):
        self.out, self.tools, self.config = out, tools, config
        self.env = os.environ.copy()
        self.env['PATH'] = str(Path(tools['coverm']).parent) + os.pathsep + self.env.get('PATH', '')
        self.env.update({'TMPDIR': str(out / 'tmp'), 'LC_ALL': 'C', 'OMP_NUM_THREADS': '1'})
        self.records = []

    def command(self, stage, argv):
        return {'stage': stage, 'argv': list(map(str, argv)), 'command': ' '.join(shlex.quote(str(a)) for a in argv),
                'start_utc': datetime.datetime.now(datetime.timezone.utc).isoformat()}

    def finish(self, records, start, processes):
        elapsed = time.monotonic() - start
        for rec, process in zip(records, processes):
            rec.update({'exit_code': process.returncode, 'wall_seconds_group': elapsed})
            self.records.append(rec)
        write_json(self.out / 'logs/commands.json', self.records)

    def wait(self, processes, stage):
        next_message = time.monotonic() + 30
        failure_at = None
        def stop(process, sig=signal.SIGTERM):
            try:
                os.killpg(process.pid, sig)
            except ProcessLookupError:
                pass
        try:
            while any(p.poll() is None for p in processes):
                if any(p.poll() not in (None, 0) for p in processes):
                    if failure_at is None:
                        failure_at = time.monotonic()
                    for p in processes:
                        if p.poll() is None:
                            stop(p, signal.SIGKILL if time.monotonic() - failure_at > 15 else signal.SIGTERM)
                if time.monotonic() >= next_message:
                    log(stage + ': en ejecución; detalles en logs/')
                    next_message = time.monotonic() + 30
                time.sleep(0.5)
        except BaseException:
            for p in processes:
                if p.poll() is None:
                    stop(p)
            raise
        finally:
            for p in processes:
                try:
                    p.wait(timeout=15)
                except subprocess.TimeoutExpired:
                    stop(p, signal.SIGKILL)
                    p.wait()

    def measured(self, stage, argv):
        timer = Path('/usr/bin/time')
        if timer.is_file():
            return [str(timer), '-v', '-o', str(self.out / ('logs/' + stage + '.resources.txt'))] + list(map(str, argv))
        return list(map(str, argv))

    def run(self, stage, argv, stdout=None):
        rec = self.command(stage, argv)
        log(stage + ': ' + rec['command'])
        start = time.monotonic()
        with open(stdout or self.out / ('logs/' + stage + '.stdout.txt'), 'wb') as output, \
                (self.out / ('logs/' + stage + '.stderr.txt')).open('wb') as err:
            p = subprocess.Popen(self.measured(stage, argv), stdout=output, stderr=err, env=self.env, start_new_session=True)
            try:
                self.wait([p], stage)
            finally:
                self.finish([rec], start, [p])
        if p.returncode != 0:
            error_file = self.out / ('logs/' + stage + '.stderr.txt')
            log('Detalle del error de ' + stage + ' (últimas 20 líneas):')
            for line in error_file.read_text(errors='replace').splitlines()[-20:]:
                print('  ' + line, flush=True)
            raise RuntimeError('{} falló ({}). Consultar {}'.format(stage, p.returncode, error_file))

    def map_sort(self, stage, reference, r1, r2, bam, threads=None):
        argv1 = [self.tools['minimap2'], '-ax', 'sr', '--secondary=no', '-t', str(threads or self.config['mapper_threads']),
                 str(reference), str(r1), str(r2)]
        argv2 = [self.tools['samtools'], 'sort', '-@', str(self.config['sort_threads']), '-m', '1G',
                 '-T', str(self.out / ('tmp/' + stage)), '-o', str(bam), '-']
        recs = [self.command(stage + '_map', argv1), self.command(stage + '_sort', argv2)]
        log(stage + ': ' + recs[0]['command'] + ' | ' + recs[1]['command'])
        start = time.monotonic()
        with (self.out / ('logs/' + stage + '_map.stderr.txt')).open('wb') as e1, \
                (self.out / ('logs/' + stage + '_sort.stderr.txt')).open('wb') as e2:
            p1 = subprocess.Popen(self.measured(stage + '_map', argv1), stdout=subprocess.PIPE, stderr=e1, env=self.env, start_new_session=True)
            try:
                p2 = subprocess.Popen(self.measured(stage + '_sort', argv2), stdin=p1.stdout, stderr=e2, env=self.env, start_new_session=True)
            except BaseException:
                p1.stdout.close()
                os.killpg(p1.pid, signal.SIGTERM)
                p1.wait()
                raise
            p1.stdout.close()
            try:
                self.wait([p1, p2], stage)
            finally:
                self.finish(recs, start, [p1, p2])
        require(p1.returncode == p2.returncode == 0, 'Fallo en tubería de mapeo/ordenamiento: ' + stage)

    def quantify(self, stage, bam, definition, aligned, result):
        # CoverM 0.6.1 rejects --reference together with --bam-files.
        # The BAM header contains contig lengths; the definition maps them to MAGs.
        self.run(stage, [self.tools['coverm'], 'genome', '--bam-files', str(bam),
                        '--genome-definition', str(definition), '--methods', 'count', 'mean', 'covered_bases',
                        'length', 'relative_abundance', '--min-read-percent-identity', str(self.config['identity_percent']),
                        '--min-read-aligned-percent', str(aligned), '--min-covered-fraction', '0',
                        '--contig-end-exclusion', '0', '--exclude-supplementary',
                        '--threads', str(self.config['coverm_threads']), '--output-format', 'dense',
                        '--output-file', str(result)])

    def validate_bam(self, label, bam, contigs, expected_total):
        sam = self.tools['samtools']
        self.run(label + '_quickcheck', [sam, 'quickcheck', '-v', str(bam)])
        header = self.out / ('logs/' + label + '_header.sam')
        self.run(label + '_header', [sam, 'view', '-H', str(bam)], stdout=header)
        observed, coordinate = {}, False
        with header.open() as handle:
            for line in handle:
                fields = line.rstrip().split('\t')
                if fields[0] == '@HD':
                    coordinate = 'SO:coordinate' in fields
                if fields[0] == '@SQ':
                    parts = dict(x.split(':', 1) for x in fields[1:])
                    require(parts['SN'] not in observed, 'SQ duplicado')
                    observed[parts['SN']] = int(parts['LN'])
        require(coordinate and observed == contigs, 'BAM con referencia u orden inesperados')
        # flagstat counts primary records in 1.12; supplementary and secondary stay separate.
        flagfile = self.out / ('logs/' + label + '_flagstat.json')
        self.run(label + '_flagstat', [sam, 'flagstat', '-@', str(self.config['sort_threads']), '-O', 'json', str(bam)], stdout=flagfile)
        flag = json.loads(flagfile.read_text())
        groups = [flag['QC-passed reads'], flag['QC-failed reads']]
        totals = {key: sum(int(x.get(key, 0)) for x in groups) for key in
                  ['total', 'secondary', 'supplementary', 'read1', 'read2', 'paired in sequencing']}
        primary = totals['total'] - totals['secondary'] - totals['supplementary']
        require(primary == expected_total, 'BAM no contiene el total fastp: {} vs {}'.format(primary, expected_total))
        require(totals['secondary'] == 0, 'Se emitieron alineamientos secundarios inesperados')
        require(totals['read1'] == totals['read2'] == expected_total // 2, 'Conteos R1/R2 distintos del manifiesto')
        require(totals['paired in sequencing'] == expected_total, 'Lecturas sin bandera paired-end')
        return {'primary_records': primary, **totals}


def synthetic_pilot(runner):
    dest = runner.out / 'smoke'
    dest.mkdir()
    rng = random.Random(20261207)
    seqs = {k: ''.join(rng.choice('ACGT') for _ in range(2500)) for k in ['SMOKE_A', 'SMOKE_B', 'SMOKE_ZERO']}
    ref, definition = dest / 'reference.fna', dest / 'genomes.tsv'
    ref.write_text(''.join('>{}|0000001\n{}\n'.format(k, s) for k, s in seqs.items()))
    definition.write_text(''.join('{}\t{}|0000001\n'.format(k, k) for k in seqs))
    r1, r2 = dest / 'R1.fastq', dest / 'R2.fastq'
    reads = []
    complement = str.maketrans('ACGT', 'TGCA')
    for mag in ['SMOKE_A', 'SMOKE_B']:
        for i, pos in enumerate([100, 500, 900, 1300, 1700]):
            fragment = seqs[mag][pos:pos + 350]
            reads.append(('{}_{}'.format(mag, i), fragment[:151], fragment[-151:].translate(complement)[::-1]))
    for i in range(2):
        reads.append(('UNMAPPED_' + str(i), ''.join(rng.choice('ACGT') for _ in range(151)),
                      ''.join(rng.choice('ACGT') for _ in range(151))))
    for path, mate in [(r1, 1), (r2, 2)]:
        path.write_text(''.join('@{}/{}\n{}\n+\n{}\n'.format(x[0], mate, x[mate], 'I' * 151) for x in reads))
    bam = dest / 'smoke.bam'
    runner.map_sort('00_smoke', ref, r1, r2, bam, threads=2)
    bamcheck = runner.validate_bam('00_smoke', bam, {k + '|0000001': 2500 for k in seqs}, 24)
    for aligned in runner.config['aligned_percent']:
        table = dest / ('coverm_{}.tsv'.format(aligned))
        runner.quantify('00_smoke_coverm_{}'.format(aligned), bam, definition, aligned, table)
        data, unmapped = parse_coverm(table, {k: 2500 for k in seqs}, 24)
        require({k: x['count'] for k, x in data.items()} == {'SMOKE_A': 10, 'SMOKE_B': 10, 'SMOKE_ZERO': 0},
                'Prueba sintética: conteos inesperados')
        require(abs(unmapped - 100 * 4 / 24) < 0.01, 'Prueba sintética: fracción unmapped inesperada')
    write_json(dest / 'PASS.json', {'status': 'PASS', 'primary_reads': 24, 'expected_mapped_reads': 20,
                                  'expected_unmapped_reads': 4, 'bam_check': bamcheck})
    log('Prueba sintética correcta: 20 lecturas asignadas, 4 sin asignación, un genoma con cero.')


def resources(out):
    mem = {}
    for line in Path('/proc/meminfo').read_text().splitlines():
        key, value = line.split(':', 1)
        mem[key] = int(value.strip().split()[0]) * 1024
    available = mem['MemAvailable']
    cpus = len(os.sched_getaffinity(0)) if hasattr(os, 'sched_getaffinity') else os.cpu_count()
    limits = {}
    for path in ['/sys/fs/cgroup/memory.max', '/sys/fs/cgroup/memory.current',
                 '/sys/fs/cgroup/memory/memory.limit_in_bytes', '/sys/fs/cgroup/memory/memory.usage_in_bytes']:
        if Path(path).is_file():
            limits[path] = Path(path).read_text().strip()
    for limit, current in [('/sys/fs/cgroup/memory.max', '/sys/fs/cgroup/memory.current'),
                           ('/sys/fs/cgroup/memory/memory.limit_in_bytes', '/sys/fs/cgroup/memory/memory.usage_in_bytes')]:
        if limits.get(limit, '').isdigit() and limits.get(current, '').isdigit():
            available = min(available, int(limits[limit]) - int(limits[current]))
    scheduler = {k: os.environ[k] for k in ['SLURM_CPUS_PER_TASK', 'NSLOTS', 'PBS_NP', 'SLURM_JOB_ID'] if k in os.environ}
    for key in ['SLURM_CPUS_PER_TASK', 'NSLOTS', 'PBS_NP']:
        if scheduler.get(key, '').isdigit():
            cpus = min(cpus, int(scheduler[key]))
    quota = Path('/sys/fs/cgroup/cpu.max')
    if quota.is_file():
        parts = quota.read_text().split()
        limits[str(quota)] = ' '.join(parts)
        if len(parts) == 2 and parts[0].isdigit():
            cpus = min(cpus, max(1, int(parts[0]) // int(parts[1])))
    return {'available_ram_bytes_effective': available, 'available_cpus_effective': cpus,
            'free_disk_bytes': shutil.disk_usage(out).free, 'cgroup_limits': limits,
            'scheduler': scheduler, 'load_average': os.getloadavg()}


def preflight(out, config, runner):
    inputs = out / 'insumos'
    for filename, expected in config['input_sha256'].items():
        require(sha256(inputs / filename) == expected, 'Insumo alterado: ' + filename)
    require(sha256(inputs / 'metadata.csv') == config['metadata_sha256'], 'Metadata alterada')
    for relative, expected in config['drep_files'].items():
        path = Path(config['source_root']) / relative
        require(sha256(path) == expected, 'El catálogo dRep cambió: ' + str(path))
    reps, reads, taxonomy = rows(inputs / 'representantes.tsv'), rows(inputs / 'lecturas_51.tsv'), rows(inputs / 'taxonomia_representantes.tsv')
    require(len(reps) == len({x['genome'] for x in reps}) == config['expected_representatives'], 'Catálogo no único/incompleto')
    require(len(reads) == len({x['sample_id'] for x in reads}) == config['expected_samples'], 'Muestras no únicas/incompletas')
    with (inputs / 'metadata.csv').open(newline='') as handle:
        metadata = list(csv.DictReader(handle))
    require(len(metadata) == len(reads) and {x['sample_id'] for x in metadata} == {x['sample_id'] for x in reads},
            'Los IDs de las lecturas no coinciden con la metadata canónica')
    tax = {x['representative_id']: x for x in taxonomy}
    require(len(tax) == len(taxonomy) == len(reps), 'Taxonomía no única')
    require(set(tax) == {Path(x['genome']).stem for x in reps}, 'IDs taxonómicos distintos del catálogo')
    for source, expected in sorted({(x['gtdb_source'], x['gtdb_sha256']) for x in taxonomy}):
        require(sha256(source) == expected, 'El reporte GTDB cambió: ' + source)
    for row in reps:
        path = Path(row['fasta_path'])
        require(path.is_file() and path.stat().st_size == int(row['bytes']), 'FASTA faltante/cambiado: ' + str(path))
        require(tax[path.stem]['cluster_id'] == row['cluster_id'], 'Clúster inconsistente: ' + path.stem)
    for row in reads:
        for mate in ['R1', 'R2']:
            path = Path(row[mate])
            require(path.is_file() and path.stat().st_size == int(row['bytes_' + mate]), 'FASTQ faltante/cambiado: ' + str(path))
    pilot = next(x for x in reads if x['sample_id'] == config['pilot_sample'])
    fastp = Path(pilot['R1']).parent.parent / 'fastp_reports' / (config['pilot_sample'] + '.fastp.json')
    require(sha256(fastp) == pilot['report_sha256'], 'Reporte fastp cambió')
    expected_total = 2 * int(pilot['expected_read_pairs'])
    require(json.loads(fastp.read_text())['summary']['after_filtering']['total_reads'] == expected_total, 'Conteo fastp inconsistente')
    with gzip.open(pilot['R1'], 'rt') as a, gzip.open(pilot['R2'], 'rt') as b:
        for _ in range(100):
            one, two = [a.readline().rstrip() for _ in range(4)], [b.readline().rstrip() for _ in range(4)]
            for read in [one, two]:
                require(read[0].startswith('@') and read[2].startswith('+') and len(read[1]) == len(read[3]) > 0, 'FASTQ inválido')
            require(re.sub(r'/[12]$', '', one[0].split()[0]) == re.sub(r'/[12]$', '', two[0].split()[0]), 'FASTQ despareados en primeras 100 lecturas')
    resource = resources(out)
    write_json(out / '04_recursos_iniciales.json', resource)
    require(resource['available_ram_bytes_effective'] >= config['minimum_available_ram_gib'] * GIB, 'RAM disponible insuficiente para este piloto')
    require(resource['free_disk_bytes'] >= config['minimum_free_disk_gib'] * GIB, 'Disco libre insuficiente para este piloto')
    require(resource['available_cpus_effective'] >= 8, 'Menos de 8 CPU disponibles/asignadas')
    # mapper plus compression and coordinating threads fit within affinity/allocation.
    config['mapper_threads'] = min(config['mapper_threads'], max(2, resource['available_cpus_effective'] - config['sort_threads'] - 3))
    config['coverm_threads'] = min(config['coverm_threads'], resource['available_cpus_effective'])
    for name, executable in runner.tools.items():
        require(Path(executable).is_file() and os.access(executable, os.X_OK), 'Ejecutable no disponible: ' + executable)
        runner.run('version_' + name, [executable, '--version'])
        version = (out / ('logs/version_' + name + '.stdout.txt')).read_text(errors='replace')
        require(version.splitlines()[0].strip() == config['versions'][name], 'Versión cambió: ' + name + ': ' + version[:100])
    shutil.copyfile(fastp, inputs / 'CC3_2.fastp.json')
    write_json(out / '04_parametros_efectivos.json', config)
    return reps, pilot, tax, expected_total


def produce_tables(out, results, taxonomy, sample):
    for aligned, (quant, unmapped) in results.items():
        table = []
        for mag in sorted(quant):
            tax = taxonomy[mag]
            row = {'sample_id': sample, 'mag_id': mag, 'cluster_id': tax['cluster_id'],
                   'representative_origin_sample': tax['representative_sample_id'],
                   'cluster_has_taxonomic_conflict': tax['assigned_rank_conflict_in_cluster'],
                   'classification_representative': tax['representative_classification']}
            row.update({rank: tax[rank] for rank in RANKS})
            row.update(quant[mag])
            table.append(row)
        write_tsv(out / ('tablas/04_CC3_2_MAGs_95id_{}aln.tsv'.format(aligned)), table)
        groups = {}
        for mag, values in quant.items():
            tax = taxonomy[mag]
            path = []
            for prefix, rank in zip(PREFIXES, RANKS):
                path.append(prefix + '__' + (tax[rank] or 'unclassified'))
                for cutoff in [0, 0.10, 0.50]:
                    key = (rank, ';'.join(path), cutoff)
                    if key not in groups:
                        groups[key] = {'sample_id': sample, 'rank': rank, 'taxon_path': key[1], 'minimum_covered_fraction': cutoff,
                                       'read_count': 0, 'coverm_relative_abundance_pct_sum': 0.0, 'n_MAGs_passing': 0,
                                       'n_MAGs_with_cluster_conflict': 0}
                    if values['count'] > 0 and values['covered_fraction'] >= cutoff:
                        g = groups[key]
                        g['read_count'] += values['count']
                        g['coverm_relative_abundance_pct_sum'] += values['relative_abundance_pct']
                        g['n_MAGs_passing'] += 1
                        g['n_MAGs_with_cluster_conflict'] += int(tax['assigned_rank_conflict_in_cluster'])
        write_tsv(out / ('tablas/04_CC3_2_taxonomia_95id_{}aln.tsv'.format(aligned)), [groups[k] for k in sorted(groups)])
    loose, strict = results[75][0], results[90][0]
    for mag in loose:
        require(strict[mag]['count'] <= loose[mag]['count'], 'Filtro más estricto aumentó lecturas: ' + mag)
        require(strict[mag]['covered_bases'] <= loose[mag]['covered_bases'], 'Filtro más estricto aumentó bases cubiertas: ' + mag)
    write_tsv(out / 'tablas/04_sensibilidad_alineamiento.tsv', [
        {'mag_id': mag, 'reads_75': loose[mag]['count'], 'reads_90': strict[mag]['count'],
         'covered_fraction_75': loose[mag]['covered_fraction'], 'covered_fraction_90': strict[mag]['covered_fraction'],
         'lost_reads_90_vs_75': loose[mag]['count'] - strict[mag]['count']} for mag in sorted(loose)])


def make_archive(out):
    """Only small reproducibility files; never package real FASTA, index or BAM."""
    candidates = [p for p in out.iterdir() if p.is_file() and p.suffix in ['.py', '.json', '.md']]
    for folder in ['insumos', 'tablas', 'logs', 'smoke']:
        candidates.extend(p for p in (out / folder).rglob('*') if p.is_file() and p.suffix not in ['.bam', '.bai', '.mmi'])
    candidates.extend(p for p in (out / 'reference').glob('*') if p.name in ['manifest_1540.tsv', 'reference_summary.json'])
    candidates = sorted(set(candidates))
    sums = out / 'SHA256SUMS.txt'
    sums.write_text(''.join('{}  {}\n'.format(sha256(p), p.relative_to(out).as_posix()) for p in candidates))
    archive = out / 'revision_piloto_coverm_CC3_2.tar.gz'
    with tarfile.open(archive, 'w:gz') as tar:
        for path in candidates + [sums]:
            tar.add(path, arcname=out.name + '/' + str(path.relative_to(out)), recursive=False)
    return archive


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', required=True)
    args = parser.parse_args()
    out = Path(args.out).resolve()
    for folder in ['logs', 'tablas', 'reference', 'bam', 'tmp']:
        (out / folder).mkdir(exist_ok=True)
    config = json.loads((out / 'insumos/config.json').read_text())
    tool_dir = Path(config['tool_directory'])
    runner = Runner(out, {k: str(tool_dir / k) for k in ['coverm', 'minimap2', 'samtools']}, config)
    summary = {'status': 'RUNNING', 'script_revision': config.get('script_revision', 'v1'),
               'sample_id': config['pilot_sample'], 'full_cohort_executed': False,
               'taxonomy_scope': 'asignacion_del_representante; no transferida a miembros del cluster'}
    exit_code = 1
    lock = open(out.parent.parent / 'Logs/04_piloto_coverm.lock', 'a+')
    start = time.monotonic()
    try:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise RuntimeError('Ya hay un piloto 04 activo en esta carpeta de trabajo')
        log('Inicio piloto real CC3_2; catálogo global de Bacteria y Archaea')
        reps, pilot, taxonomy, total_reads = preflight(out, config, runner)
        synthetic_pilot(runner)
        log('Registrando SHA-256 de los dos FASTQ del piloto')
        fastq_fingerprints = [fingerprint(pilot[mate]) for mate in ['R1', 'R2']]
        write_json(out / '04_fastq_fingerprints.json', fastq_fingerprints)
        ref, definition, contigs, lengths = freeze_reference(reps, out / 'reference')
        require(sum(lengths.values()) == config['expected_reference_bp'], 'Total de bases de referencia cambió')
        index = out / 'reference/catalogo_1540.mmi'
        runner.run('01_index', [runner.tools['minimap2'], '-x', 'sr', '-I', config['index_batch'],
                                '-t', str(config['mapper_threads']), '-d', str(index), str(ref)])
        index_log = (out / 'logs/01_index.stderr.txt').read_text()
        require(index.is_file() and index.stat().st_size > 0, 'Índice no generado')
        require(len(re.findall(r'\[M::mm_idx_stat[^\n]*#seq:', index_log)) == config['expected_index_parts'],
                'No se confirmó índice único; revisar logs antes de mapear')
        ref_summary = json.loads((out / 'reference/reference_summary.json').read_text())
        ref_summary.update({'index': str(index), 'index_bytes': index.stat().st_size, 'index_sha256': sha256(index),
                            'index_parts': 1, 'minimap2_version': config['versions']['minimap2'], 'index_batch': config['index_batch']})
        write_json(out / 'reference/reference_summary.json', ref_summary)
        bam = out / 'bam/CC3_2.sorted.bam'
        runner.map_sort('02_CC3_2', index, pilot['R1'], pilot['R2'], bam)
        summary['bam_check'] = runner.validate_bam('03_CC3_2', bam, contigs, total_reads)
        for record in fastq_fingerprints:
            stat = Path(record['path']).stat()
            require((stat.st_size, stat.st_mtime_ns) == (record['bytes'], record['mtime_ns']), 'FASTQ modificado durante mapeo')
        runner.run('03_index_bam', [runner.tools['samtools'], 'index', '-@', str(config['sort_threads']), str(bam)])
        results = {}
        for aligned in config['aligned_percent']:
            target = out / ('tablas/04_coverm_95id_{}aln_raw.tsv'.format(aligned))
            runner.quantify('04_coverm_{}'.format(aligned), bam, definition, aligned, target)
            results[aligned] = parse_coverm(target, lengths, total_reads)
        produce_tables(out, results, taxonomy, config['pilot_sample'])
        summary.update({'status': 'COMPLETED', 'total_input_individual_reads': total_reads,
                        'total_input_read_pairs': total_reads // 2, 'n_MAGs': len(lengths), 'reference_bp': sum(lengths.values()),
                        'bam': str(bam), 'bam_bytes': bam.stat().st_size, 'metrics_by_aligned_percent': {}})
        for aligned, (data, unmapped) in results.items():
            summary['metrics_by_aligned_percent'][aligned] = {
                'reads_passing': sum(x['count'] for x in data.values()),
                'read_recruitment_pct': 100.0 * sum(x['count'] for x in data.values()) / total_reads,
                'coverm_unmapped_pct': unmapped, 'n_MAGs_any_read': sum(x['count'] > 0 for x in data.values()),
                'n_MAGs_breadth10': sum(x['detected_breadth10'] for x in data.values()),
                'n_MAGs_breadth50': sum(x['detected_breadth50'] for x in data.values())}
        summary['limitations'] = [
            'Solo CC3_2; las 51 muestras todavía no se han cuantificado contra este catálogo.',
            'Conteos de lecturas individuales R1+R2; no son conteos de pares ni de células.',
            'La alineación primaria puede ser ambigua; no se exigió MAPQ mínimo ni proper-pair.',
            'Las discrepancias taxonómicas de cinco clústeres permanecen señaladas.',
            'Los cortes de fracción cubierta 0.10/0.50 son exploratorios; no validan por sí solos presencia.',
            'Los porcentajes de CoverM y Kaiju no son directamente equivalentes sin armonizar taxonomía y denominadores.']
        exit_code = 0
        log('PILOTO COMPLETO: tablas de MAGs y taxones generadas; BAM e índice conservados.')
    except BaseException as exc:
        summary.update({'status': 'FAILED', 'error': str(exc), 'exception_type': type(exc).__name__})
        (out / 'logs/error_traceback.txt').write_text(traceback.format_exc())
        log('ERROR: ' + str(exc))
    finally:
        summary['wall_seconds_total'] = time.monotonic() - start
        write_json(out / '04_resumen.json', summary)
        archive = make_archive(out)
        log('Archivo para revisar: ' + str(archive))
        log('ESTADO FINAL: ' + summary['status'])
        lock.close()
    return exit_code


if __name__ == '__main__':
    signal.signal(signal.SIGTERM, lambda *_: (_ for _ in ()).throw(KeyboardInterrupt('SIGTERM recibido')))
    sys.exit(main())
