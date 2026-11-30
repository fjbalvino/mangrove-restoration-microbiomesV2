"""Meaningful archive-integrity and local-input preservation tests (no study data)."""
from pathlib import Path
import csv
import hashlib
import importlib.util
import io
import json
import tempfile
import unittest
import zipfile

MODULE=Path(__file__).resolve().parents[1]/'code/prepare_inputs.py'
spec=importlib.util.spec_from_file_location('prepare_inputs',MODULE)
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)

class ArchiveTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name)
    def archive(self,extra=None,corrupt=False):
        payload={'source_data/sample_design.tsv':b'sample_id\nexample\n',
                 'source_data/primary_normalized.tsv':b'KO\texample\nK00001\t1\n',
                 'documents/manuscript.md':b'# Test source\n',
                 'provenance/verified_facts.json':b'{}',
                 'code/editorial_content.py':'\n'.join(f'{key} = {{}}' for key in sorted(m.EDITORIAL_KEYS)).encode()}
        buf=io.StringIO();w=csv.writer(buf,delimiter='\t');w.writerow(['file','bytes','sha256'])
        for name,data in payload.items():w.writerow([name,len(data),hashlib.sha256(data).hexdigest()])
        if corrupt:payload['documents/manuscript.md']=b'changed'
        p=self.root/'test.zip'
        with zipfile.ZipFile(p,'w') as z:
            for name,data in payload.items():z.writestr(m.PREFIX+name,data)
            z.writestr(m.PREFIX+'provenance/SHA256SUMS.tsv',buf.getvalue())
            if extra:z.writestr(extra,b'not covered')
        return p,hashlib.sha256(p.read_bytes()).hexdigest()
    def test_valid_archive_and_literal_content(self):
        p,sha=self.archive();payload,_=m.validated_payload(p,sha)
        self.assertEqual(set(json.loads(payload['inputs/editorial_content.json'])),m.EDITORIAL_KEYS)
        self.assertFalse(any(x.startswith('code/') for x in payload))
    def test_archive_identity_is_enforced(self):
        p,_=self.archive()
        with self.assertRaisesRegex(ValueError,'SHA-256'):m.validated_payload(p,'0'*64)
    def test_each_member_checksum_is_enforced(self):
        p,sha=self.archive(corrupt=True)
        with self.assertRaisesRegex(ValueError,'Payload checksum'):m.validated_payload(p,sha)
    def test_unmanifested_members_are_rejected(self):
        p,sha=self.archive(extra=m.PREFIX+'unexpected.txt')
        with self.assertRaisesRegex(ValueError,'cover exactly'):m.validated_payload(p,sha)
    def test_parent_traversal_is_rejected(self):
        p,sha=self.archive(extra=m.PREFIX+'../escape.txt')
        with self.assertRaisesRegex(ValueError,'Unsafe'):m.validated_payload(p,sha)
    def test_editorial_code_is_not_executed(self):
        with self.assertRaises((ValueError,TypeError)):
            m.editorial_literals("TITLE = __import__('os').getcwd()")
    def test_local_edits_are_preserved(self):
        p,sha=self.archive();destination=self.root/'clone'
        m.install(p,sha,destination)
        target=destination/'documents/manuscript.md';target.write_text('local edits')
        with self.assertRaisesRegex(ValueError,'Local input differs'):m.install(p,sha,destination)
        self.assertEqual(target.read_text(),'local edits')
    def test_symlink_escape_is_rejected(self):
        p,sha=self.archive();destination=self.root/'clone';destination.mkdir()
        outside=self.root/'outside';outside.mkdir()
        (destination/'source_data').symlink_to(outside,target_is_directory=True)
        with self.assertRaisesRegex(ValueError,'escapes'):m.install(p,sha,destination)
        self.assertEqual(list(outside.iterdir()),[])

if __name__=='__main__':unittest.main()
