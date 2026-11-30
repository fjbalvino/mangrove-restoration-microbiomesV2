"""Install the verified supplementary archive without publishing its data in Git.

Only Python standard-library modules are needed. Editorial constants are parsed
as literals, never executed from the archive. All validation precedes writes.
"""
from pathlib import Path, PurePosixPath
import argparse
import ast
import csv
import hashlib
import io
import json
import os
import stat
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parent.parent
PREFIX = 'Supplementary_Data_1/'
EDITORIAL_KEYS = {'TITLE', 'RUNNING', 'KEYWORDS', 'BIB', 'CAPTIONS',
                  'SUPP_METHODS', 'AUTHOR_NOTES'}


def safe_relative(name):
    path = PurePosixPath(name)
    if (not name or '\\' in name or path.is_absolute() or
            '..' in path.parts or ':' in name or path.as_posix() != name):
        raise ValueError(f'Unsafe archive path: {name!r}')
    return path


def editorial_literals(source):
    values = {}
    for node in ast.parse(source).body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1:
            target = node.targets[0]
            if isinstance(target, ast.Name) and target.id in EDITORIAL_KEYS:
                values[target.id] = ast.literal_eval(node.value)
    if set(values) != EDITORIAL_KEYS:
        raise ValueError('The archive is missing required editorial constants')
    return values


def validated_payload(archive, expected_sha256):
    raw = Path(archive).read_bytes()
    actual = hashlib.sha256(raw).hexdigest()
    if actual != expected_sha256:
        raise ValueError(f'Archive SHA-256 mismatch: expected {expected_sha256}, got {actual}')
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        infos = z.infolist()
        names = [i.filename for i in infos]
        if len(set(names)) != len(names):
            raise ValueError('Duplicate ZIP members')
        if sum(i.file_size for i in infos) > 512 * 1024**2:
            raise ValueError('Unexpected uncompressed archive size')
        for info in infos:
            safe_relative(info.filename.rstrip('/') if info.is_dir() else info.filename)
            if not info.filename.startswith(PREFIX):
                raise ValueError('Unexpected archive root')
            if stat.S_ISLNK(info.external_attr >> 16):
                raise ValueError('Archive symlinks are not accepted')
        manifest = PREFIX + 'provenance/SHA256SUMS.tsv'
        rows = list(csv.DictReader(io.StringIO(z.read(manifest).decode()), delimiter='\t'))
        files = {i.filename for i in infos if not i.is_dir()}
        checked = set()
        for row in rows:
            rel = safe_relative(row['file']).as_posix()
            member = PREFIX + rel
            if member in checked:
                raise ValueError('Duplicate checksum entries')
            content = z.read(member)
            if len(content) != int(row['bytes']) or hashlib.sha256(content).hexdigest() != row['sha256']:
                raise ValueError(f'Payload checksum mismatch: {rel}')
            checked.add(member)
        if checked != files - {manifest}:
            raise ValueError('Checksum manifest does not cover exactly the archive files')
        payload = {}
        for name in sorted(files):
            rel = name[len(PREFIX):]
            if rel.startswith(('source_data/', 'provenance/')) or rel == 'documents/manuscript.md':
                payload[rel] = z.read(name)
        constants = editorial_literals(z.read(PREFIX + 'code/editorial_content.py').decode())
        payload['inputs/editorial_content.json'] = json.dumps(constants, ensure_ascii=False, indent=2).encode()
        required = {'source_data/sample_design.tsv', 'source_data/primary_normalized.tsv',
                    'documents/manuscript.md', 'provenance/verified_facts.json'}
        if not required <= payload.keys():
            raise ValueError('Required source files are missing')
    return payload, actual


def install(archive, expected_sha256, destination=ROOT, replace=False):
    payload, digest = validated_payload(archive, expected_sha256)
    destination = Path(destination).resolve()
    # Refuse a local symlink that would redirect input writes outside the clone.
    for rel, content in payload.items():
        path = destination / rel
        if not path.resolve().is_relative_to(destination):
            raise ValueError(f'Destination escapes the repository: {rel}')
        if path.exists() and path.read_bytes() != content and not replace:
            raise ValueError(f'Local input differs: {rel}; preserve your edits or use --replace-inputs intentionally')
    for rel, content in payload.items():
        path = destination / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as fh:
            fh.write(content)
            tmp = Path(fh.name)
        os.replace(tmp, path)
    print(f'Installed {len(payload)} verified local input files; SHA-256 {digest}')
    return digest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path)
    parser.add_argument('--replace-inputs', action='store_true', help='Replace differing local inputs after validating the released archive')
    args = parser.parse_args()
    config = json.loads((ROOT / 'config/bundle.json').read_text())
    install(args.archive, config['sha256'], replace=args.replace_inputs)


if __name__ == '__main__':
    main()
