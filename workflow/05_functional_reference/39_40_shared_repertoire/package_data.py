"""Assemble the integrated Supplementary Data 1 outside version control."""
import argparse
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile, ZIP_DEFLATED
import json
import pandas as pd
import numpy as np
from tables import generate

p=argparse.ArgumentParser(description=__doc__)
for name in ['archive','a22','a23','a26','plot26','previous','current','out']:
    p.add_argument('--'+name,required=True,type=Path)
args=p.parse_args()
assets={}

def add(key,data):
    if key in assets:
        raise ValueError('Duplicate path '+key)
    assets[key]=data

def put(path,folder):
    add(folder+'/'+path.name,path.read_bytes())

if sha256(args.archive.read_bytes()).hexdigest()!='86ea9f5b2d7f6aca347af4613e94647b29589eaf90b65daf066f32b276b16d86':
    raise ValueError('Expected original Supplementary Data 1 (0.5.0)')
if (not json.loads((args.current/'run_summary.json').read_text())['status']=='complete' or
    not json.loads((args.a22/'22_independent_validation.json').read_text())['all_passed'] or
    not json.loads((args.a26/'independent_validation.json').read_text())['passed']):
    raise ValueError('Incomplete source analysis')
for root in [args.previous,args.current]:
    for key,checksum in json.loads((root/'run_summary.json').read_text())['output_sha256'].items():
        if sha256((root/key).read_bytes()).hexdigest()!=checksum:
            raise ValueError('Changed output '+key)

with ZipFile(args.archive) as old:
    for key in old.namelist():
        if key.startswith('tables/Table_') and not key.startswith(('tables/Table_S3','tables/Table_S6','tables/Table_S10')):
            add(key,old.read(key))
        elif key.startswith(('enrichment/','enrichment_single_KO/')) and not key.endswith('parameters.json'):
            add(key.replace('_Figure4A',''),old.read(key))
        elif key.startswith('environment_models/') and key.endswith('.csv'):
            add(key,old.read(key))
        elif key.startswith('source_data/') and not Path(key).name.startswith((
            'chemical_covariation','HI_', 'hill_', 'beta_', 'taxonomic_', 'ordination_', 'scope.',
            'metadata.', 'grupos_', 'muestras.', 'parcelas.', 'medias_estadio_', 'index_definition')):
            add(key,old.read(key))
with TemporaryDirectory() as tmp:
    generated=Path(tmp)/'tables'
    generate(args.previous,args.current,generated)
    for f in generated.iterdir():
        put(f,'tables')
put(Path(__file__).with_name('Table_S10.tsv'),'tables')
for folder,source in [('22',args.a22),('23',args.a23),('26',args.a26)]:
    for f in source.glob('*.csv'):
        if not f.name.startswith(('22_null_', '22_permutations_', 'legacy_')):
            put(f,folder)
put(args.plot26/'26_figure_source_data.csv','26')
for i in range(35,41):
    root=args.previous if i<39 else args.current
    (folder,)=root.glob(f'{i}_*[0-9]')
    for f in folder.rglob('*'):
        if not f.name.endswith(('.csv','.csv.gz')) or f.name.startswith(('11_universo_completo','05_aportes_CLR')):
            continue
        add(str(i)+'/'+str(f.relative_to(folder)),f.read_bytes())
# Validate the overlapping outputs before carrying forward any legacy tables.
from io import BytesIO
def frame(name):
    return pd.read_csv(BytesIO(assets[name]),sep='\t' if name.endswith('.tsv') else ',')
a=frame('22/22_design_51.csv')
b=frame('39/resultados/01_diseno.csv')
assert set(a.sample_id)==set(b.sample_id) and len(a)==51
for col in ['profile_id','locality','depth_cm']:
    assert a.set_index('sample_id')[col].equals(b.set_index('sample_id').loc[a.sample_id,col])
np.testing.assert_allclose(frame('26/composition_tests.csv').q_BH_primary[:2],[.0581,.0581])
np.testing.assert_allclose(frame('22/22_primary_tests.csv').p_Holm_4[:2],[.0324,.00024])
new=frame('40/tests.csv').query("layer=='KO_all'").iloc[:2]
old=frame('tables/Table_S7A.tsv').query("layer=='KO'")
np.testing.assert_allclose(new[['estimate','p']],old[['effect','p']],atol=1e-10)
add('README.txt',Path(__file__).with_name('DATA.txt').read_bytes())
add('checksums.sha256',''.join(sha256(data).hexdigest()+'  '+key+'\n' for key,data in sorted(assets.items())).encode())
with ZipFile(args.out,'x',compression=ZIP_DEFLATED) as package:
    for key,data in sorted(assets.items()):
        package.writestr(key,data)
with ZipFile(args.out) as package:
    assert package.testzip() is None
print('Checked',len(assets),'files in',args.out.name)
