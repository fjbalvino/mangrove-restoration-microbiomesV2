"""Load the single current metadata file; fail rather than select a dated copy."""
from pathlib import Path
import argparse, hashlib, json
import pandas as pd

def load_current_metadata(path, manifest=None):
 path=Path(path)
 manifest=Path(manifest) if manifest else Path(__file__).parents[2]/'config'/'canonical_metadata.json'
 spec=json.loads(manifest.read_text())
 if path.name!=spec['canonical_filename']:
  raise ValueError('Use '+spec['canonical_filename']+'; dated metadata copies are historical')
 digest=hashlib.sha256(path.read_bytes()).hexdigest()
 if digest!=spec['sha256']:raise ValueError('Metadata content differs from the current reviewed version')
 m=pd.read_csv(path)
 if len(m)!=spec['n_samples'] or len(m.columns)!=spec['n_columns'] or m.sample_id.duplicated().any():
  raise ValueError('Metadata dimensions or sample identifiers are invalid')
 if m.profile_id.nunique()!=spec['n_profiles'] or not m.groupby('profile_id').depth_cm.apply(lambda v:set(v)=={5,20,40}).all():
  raise ValueError('Incomplete profile design')
 if m[spec['environmental_columns']].isna().any().any():raise ValueError('Missing environmental input')
 return m.set_index('sample_id',drop=False)

if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('metadata');p.add_argument('--manifest')
 a=p.parse_args();m=load_current_metadata(a.metadata,a.manifest)
 print(f'VALID: {len(m)} samples, {m.profile_id.nunique()} profiles, {len(m.columns)} columns')
