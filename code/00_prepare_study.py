"""Install the actual study inputs without reading a manuscript or figure values."""
import argparse
import json
import shutil
from pathlib import Path
from study_io import REPO, extract, dump, sha256


def prepare(a):
    out = a.out.resolve()
    if out.exists():
        raise ValueError('Choose a new input directory; existing inputs are not overwritten')
    archives = {k: getattr(a,k).resolve() for k in ('cohort_archive','gene_analysis','gene_matrices','enrichment')}
    expected={v['name']:v for v in json.loads((REPO/'config/input_archives.json').read_text())['archives']}
    for p in archives.values():
        if p.name not in expected or sha256(p)!=expected[p.name]['sha256']:
            raise ValueError(f'Archive differs from the study input contract: {p.name}')
    out.mkdir(parents=True)
    for k,p in archives.items():
        extract(p, out/k)
    c = out/'cohort_archive'
    extract(c/'matrices_funcionales_reporte.zip',out/'functional')
    extract(c/'Panel_biogeoquimico_CF_51_completo.zip',out/'panel')
    extract(c/'620_fisicoquimica_GPT_R_v1.zip',out/'environment')
    gene = out/'genes'
    shutil.copytree(out/'gene_analysis/Figura4',gene)
    shutil.copytree(out/'gene_matrices/Figura4/prepared',gene/'prepared',dirs_exist_ok=True)
    fields = out/'environment/620_fisicoquimica_GPT_R_v1'
    paths = dict(metadata=c/'003_metadata_integrada_canon_51.csv',
                 taxonomy=c/'tax_counts.tsv', lineages=c/'linajes.tsv',
                 ko_dictionary=c/'catalogo_kegg.tsv',
                 functional=out/'functional', panel=out/'panel',
                 field=fields, genes=gene, enrichment=out/'enrichment')
    required = [paths['metadata'], paths['taxonomy'], paths['lineages'], paths['ko_dictionary'],
                fields/'datos/Bacterias_Fisicos_y_nutrientes.xlsx',
                gene/'prepared/selected_CLR.npy',gene/'prepared/selected_genes.tsv']
    for p in required:
        if not p.is_file(): raise FileNotFoundError(p)
    files=[]
    # Track analytical files; archived prose, figures and old results are not figure inputs.
    candidates = required + list((out/'functional/matrices').glob('*.tsv'))
    candidates += [out/'functional/03_unit_annotations/annotation_patterns.json']
    candidates += list((gene/'prepared').glob('*')) + list((gene/'models').glob('*_all_results.tsv.gz'))
    candidates += [gene/'validation/selected_validation_models.csv',gene/'validation/stable_refits.csv']
    candidates += list((out/'panel/reproducibilidad').rglob('*.tsv'))
    candidates += [out/'panel/reproducibilidad/expanded_analysis/uscg_76_kegg_min_2313.lst']
    candidates += list((fields/'config').glob('*.csv'))
    candidates += list((out/'enrichment/reference').glob('*'))
    for p in sorted(set(candidates)):
        if p.is_file(): files.append(dict(path=str(p.relative_to(out)),bytes=p.stat().st_size,sha256=sha256(p)))
    dump(dict(schema='analytical-inputs-v1',
              archives=[dict(name=p.name,bytes=p.stat().st_size,sha256=sha256(p)) for p in archives.values()],
              paths={k:str(v.relative_to(out)) for k,v in paths.items()},files=files),out/'inputs.json')
    print(out/'inputs.json')


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for flag in ('cohort-archive','gene-analysis','gene-matrices','enrichment'):
        p.add_argument('--'+flag,type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    prepare(p.parse_args())
