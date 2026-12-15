"""Descriptive allocation of adjusted locality SS in fixed V2 CLR catalogues."""
import hashlib
import json
from pathlib import Path
import platform
import sys

import numpy as np
import pandas as pd


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def decompose(y, meta):
    """Additional fit of locality after stage and categorical depth."""
    def design(*cols):
        return np.column_stack([pd.get_dummies(meta[c], dtype=float) for c in cols])

    def residual(x):
        return y - x @ (np.linalg.pinv(x) @ y)

    reduced = design('restoration4', 'depth_cm')
    full = np.column_stack([reduced, design('locality')])
    assert np.linalg.matrix_rank(full) - np.linalg.matrix_rank(reduced) == 2
    r, e = residual(reduced), residual(full)
    ss = ((r - e)**2).sum(axis=0)
    total = (r**2).sum(axis=0)
    np.testing.assert_allclose(ss, total - (e**2).sum(axis=0), atol=1e-9)
    assert (total > 1e-12).all()
    return ss, total


def share(x, mask):
    return 100 * x[mask].sum() / x.sum()


def match(core, prev, abundance, sd, width, adjust_sd):
    """Closest admissible pairs first, without replacement. Stable index tie breaks."""
    a, b = np.flatnonzero(core), np.flatnonzero(~core)
    edges = []
    for i in a:
        da = abs(abundance[b] - abundance[i])
        ds = abs(sd[b] - sd[i]) if adjust_sd else np.zeros_like(da)
        ok = (prev[b] == prev[i]) & (da <= width) & (ds <= width)
        edges.extend(zip(np.hypot(da[ok], ds[ok]), [i]*ok.sum(), b[ok]))
    used = set()
    pairs = []
    for _, i, j in sorted(edges):
        if i not in used and j not in used:
            pairs.append((i, j))
            used.update((i, j))
    left, right = np.array(pairs).T
    assert len(used) == 2*len(pairs) and np.array_equal(prev[left], prev[right])
    assert max(abs(abundance[left]-abundance[right])) <= width
    if adjust_sd:
        assert max(abs(sd[left]-sd[right])) <= width
    return left, right


def run(base, matrices, out):
    if not __debug__:
        raise RuntimeError('Run without -O')
    files = [base/'26/metadata_analysis.csv', base/'40/inventario.csv',
             base/'40/nucleo.csv', matrices/'KO_complete_RPK.tsv', matrices/'PFAM_complete_RPK.tsv']
    hashes = {f.name: digest(f) for f in files}
    assert hashes == json.loads(Path(__file__).with_name('inputs.json').read_text())
    m = pd.read_csv(files[0]).sort_values(['profile_id','depth_cm']).reset_index(drop=True)
    assert m.sample_id.is_unique and m.depth_cm.tolist() == [5,20,40]*17
    g = m.groupby('profile_id')
    assert len(g) == 17 and g.size().eq(3).all()
    assert g[['locality','restoration4']].nunique().eq(1).all().all()
    ref = m.restoration4.eq('Conserved').to_numpy()
    assert m[ref].groupby('locality').size().tolist() == [3]*3
    inventory = pd.read_csv(files[1], keep_default_na=False)
    check = pd.read_csv(files[2])
    groups, grid, omissions, matched, pairs, features = [], [], [], [], [], []
    for db, path in zip(['KO','PFAM'], files[3:]):
        t = inventory[inventory.capa == db].set_index('id').sort_index()
        raw = pd.read_csv(path, sep='\t', index_col=0, keep_default_na=False)
        assert raw.index.is_unique and t.index.is_unique and set(raw) == set(m.sample_id)
        assert np.isfinite(raw.values).all() and raw.min().min() >= 0
        x = raw.loc[t.index, m.sample_id].to_numpy().T
        rel = x / raw[m.sample_id].sum().to_numpy()[:, None]
        prev = (x > 0).sum(axis=0)
        np.testing.assert_array_equal(prev, t.n_muestras)
        hit = t.q_BH.to_numpy() <= .05
        core = (rel[ref] >= .0001).all(axis=0)
        np.testing.assert_array_equal(core, t.nucleo)
        for offset in [.5, 1., 2.]:
            y = np.log(x + offset)
            y -= y.mean(axis=1, keepdims=True)
            s, v = decompose(y, m)
            for pct in [0., .005, .01, .02, .05]:
                c = ((rel[ref] >= pct/100) if pct else (x[ref] > 0)).all(axis=0)
                old = check[(check.capa == db) & np.isclose(check.umbral_pct, pct)].iloc[0]
                assert (c.sum(), (c & hit).sum()) == (old.evaluados, old.q_BH_005)
                grid.append([db, pct, offset, c.sum(), 100*c.mean(), share(s,c),
                             share(v,c), share(s/v,c), 100*s[c].sum()/v[c].sum(),
                             100*s[~c].sum()/v[~c].sum()])
            if offset == 1:
                ss, total, clr = s, v, y
        labels = np.select([core & ~hit, core & hit, ~core & hit], ['I','II','III'], default='IV')
        for group in ['I','II','III','IV']:
            k = labels == group
            groups.append([db,group,k.sum(),share(ss,k),share(total,k),share(ss/total,k)])
        abundance = np.log2(rel.mean(axis=0))
        sd = np.log2(np.sqrt(total/len(m)))
        features.append(pd.DataFrame(dict(layer=db,id=t.index,group=labels,
                        prevalence=prev,log2_mean_relative=abundance,log2_residual_rms=sd,
                        locality_ss=ss,reduced_ss=total,share_pct=100*ss/ss.sum())))
        for omit in ['all_references', *sorted(m.profile_id.unique())]:
            keep = ~ref if omit == 'all_references' else m.profile_id.ne(omit).to_numpy()
            s, v = decompose(clr[keep], m[keep])
            omissions.append([db,omit,keep.sum(),share(s,core),share(s/v,core)])
        for adj in [False, True]:
            for width in [.1, .2]:
                i,j = match(core, prev, abundance, sd, width, adj)
                matched.append([db,adj,width,len(i),100*len(i)/core.sum(),
                                np.mean(abs(abundance[i]-abundance[j])),
                                np.mean(abs(sd[i]-sd[j])),ss[i].sum()/ss[j].sum(),
                                (ss/total)[i].mean()/(ss/total)[j].mean(),
                                100*np.mean(ss[i]<ss[j])])
                pairs.extend([db,adj,width,a,b] for a,b in zip(t.index[i], t.index[j]))
    out.mkdir(parents=True, exist_ok=False)
    def write(name, rows, header):
        pd.DataFrame(rows, columns=header.split()).to_csv(out/(name+'.tsv'), sep='\t', index=False, float_format='%.12g')
    write('groups',groups,'layer group n locality_pct reduced_pct equal_scale_pct')
    write('grid',grid,'layer threshold_pct offset n feature_pct locality_pct reduced_pct equal_scale_pct core_partial_R2_pct other_partial_R2_pct')
    write('omissions',omissions,'layer omitted samples locality_pct equal_scale_pct')
    write('matched',matched,'layer match_variability caliper_log2 pairs core_coverage_pct mean_abs_gap_abundance mean_abs_gap_rms ss_ratio partial_R2_ratio core_lower_pct')
    write('pairs',pairs,'layer match_variability caliper_log2 core_id other_id')
    pd.concat(features).to_csv(out/'features.tsv',sep='\t',index=False,float_format='%.15g')
    assert hashes == {f.name: digest(f) for f in files}
    manifest = dict(inputs=hashes, script=digest(Path(__file__)), python=platform.python_version(),
                    numpy=np.__version__, pandas=pd.__version__,
                    outputs={f.name:digest(f) for f in sorted(out.glob('*.tsv'))})
    (out/'manifest.json').write_text(json.dumps(manifest, indent=2)+'\n')


if __name__ == '__main__':
    run(*map(Path,sys.argv[1:]))
