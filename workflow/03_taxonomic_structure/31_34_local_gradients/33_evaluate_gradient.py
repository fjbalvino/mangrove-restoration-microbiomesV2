"""Auditoría descriptiva de las alternativas de los análisis 31 y 32."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from trends import STAGES, check_inputs, design


def direction(v):
    steps = np.diff(v, axis=0)
    end = v[-1] - v[0]
    up = (steps >= -1e-12).all(axis=0) & (end > 1e-12)
    down = (steps <= 1e-12).all(axis=0) & (end < -1e-12)
    return up.astype(int) - down.astype(int)


def compare(mags, kaiju, mag_results, kaiju_results, out):
    """Cross stage count with response scale using the same raw matrices."""
    check_inputs(mags, "MAG")
    check_inputs(kaiju, "species")
    m = design(mags)
    pd.testing.assert_frame_equal(m, design(kaiju))
    stages = STAGES
    out.mkdir(parents=True, exist_ok=False)
    totals, diagnostics, example = [], [], []
    for source, counts, folder in [
        ("Kaiju", kaiju / "13_Kaiju_especies_conteos_pares.tsv", kaiju_results),
        ("MAGs", mags / "29_MAG_counts_95id_90aln.tsv", mag_results),
    ]:
        folder = folder / "reference_four_groups"
        table = pd.read_csv(counts, sep="\t", index_col=0)
        x = table.loc[:, m.sample_id].T.to_numpy(float)
        assert np.isfinite(x).all() and (x >= 0).all() and table.index.is_unique
        baseline = pd.read_csv(folder / "community_distance_observations.csv").set_index(
            "sample_id"
        )
        tests = pd.read_csv(folder / "community_distance_trends.csv").set_index(
            ["locality", "depth_cm"]
        )
        z = np.log(x + 1)
        clr = z - z.mean(axis=1, keepdims=True)
        logp = np.log2((x + 1) / (x.sum(axis=1, keepdims=True) + x.shape[1]))
        transforms = {"original": clr}
        if source == "Kaiju":
            prop = x / x.sum(axis=1, keepdims=True)
            mask = ((x > 0).sum(axis=0) >= 26) & (x.sum(axis=0) >= 10)
            alt = [
                ("cuentas_0.5", x, 0.5),
                ("cuentas_5", x, 5),
                ("prevalencia_26_total_10", x[:, mask], 1),
            ]
            alt.extend((f"proporcion_{p:g}", prop, p) for p in [1e-7, 1e-6, 1e-5])
            for label, xx, eps in alt:
                tmp = np.log(xx + eps)
                transforms[label] = tmp - tmp.mean(axis=1, keepdims=True)
        for (site, depth), g in m.groupby(["locality", "depth_cm"]):
            indices = [g.index[g.restoration4 == s].to_numpy() for s in stages]
            assert list(map(len, indices)) == [1, 1, 1 if site == "Tuxpan" else 2, 1, 1]
            c = indices[-1][0]
            key = {"matriz": source, "sitio": site, "cm": depth}
            for scale, data in [("CLR", clr), ("log2_proporcion", logp)]:
                vals = np.array([data[ix].mean(axis=0) for ix in indices])
                for n in [4, 5]:
                    obs = x[np.concatenate(indices[:n])].sum(axis=0) > 0
                    pattern = direction(vals[:n]) * obs
                    if scale == "log2_proporcion" and n == 4:
                        assert np.array_equal(pattern, direction(vals[:n] - vals[4]) * obs)
                    totals.append(
                        dict(
                            **key,
                            escala=scale,
                            grupos=n,
                            elegibles=int(obs.sum()),
                            crecientes=int((pattern == 1).sum()),
                            decrecientes=int((pattern == -1).sum()),
                            monotonos=int((pattern != 0).sum()),
                        )
                    )
            if site == "Cozumel" and source == "Kaiju":
                col = table.index.get_loc(665467)
                for letter, ix in zip("DEIA", indices[:4]):
                    y = logp[ix, col] - logp[c, col]
                    example.append(
                        dict(
                            **key,
                            taxid=665467,
                            estadio=letter,
                            log2_media=y.mean(),
                            razon_geometrica=2 ** y.mean(),
                            media_desviacion_absoluta=np.abs(y).mean(),
                        )
                    )
            for label, data in transforms.items():
                dist = np.linalg.norm(data - data[c], axis=1)
                means = np.array([dist[ix].mean() for ix in indices[:4]])
                repl = [
                    int(direction(np.array([means[0], means[1], dist[i], means[3]])))
                    for i in indices[2]
                ]
                test = tests.loc[site, depth]
                if label == "original":
                    ids = m.sample_id.iloc[np.concatenate(indices[:4])]
                    assert (baseline.loc[ids, "reference_sample_id"] == m.sample_id[c]).all()
                    np.testing.assert_allclose(
                        dist[ids.index], baseline.loc[ids, "distance_Aitchison"], rtol=1e-10
                    )
                    assert int(direction(means)) == test.direction
                    np.testing.assert_allclose(
                        means, [test.mean_D, test.mean_E, test.mean_I, test.mean_A]
                    )
                diagnostics.append(
                    dict(
                        **key,
                        escenario=label,
                        referencia=m.sample_id[c],
                        **dict(zip("DEIA", means)),
                        direccion=int(direction(means)),
                        perfil_I_1=dist[indices[2][0]],
                        perfil_I_2=dist[indices[2][-1]] if len(repl) > 1 else np.nan,
                        orden_con_cada_I=all(i == direction(means) for i in repl)
                        if len(repl) > 1 and direction(means) != 0
                        else None,
                        q_BH_9=test.q_BH_9 if label == "original" else np.nan,
                    )
                )
    cases = pd.DataFrame(totals)
    summary = cases.groupby(["matriz", "escala", "grupos"]).monotonos.sum()

    for source, folder in [("Kaiju", kaiju_results), ("MAGs", mag_results)]:
        for variant, scale, size in [
            ("five_groups", "CLR", 5),
            ("reference_four_groups", "log2_proporcion", 4),
        ]:
            results = pd.read_csv(folder / variant / "cell_summary.csv").sort_values(
                ["locality", "depth_cm"]
            )
            observed = cases[
                (cases.matriz == source) & (cases.escala == scale) & (cases.grupos == size)
            ].sort_values(["sitio", "cm"])
            for original, checked in [
                ("locality", "sitio"),
                ("depth_cm", "cm"),
                ("increasing", "crecientes"),
                ("decreasing", "decrecientes"),
            ]:
                np.testing.assert_array_equal(results[original], observed[checked])
    cases.to_csv(out / "patrones_por_sitio.csv", index=False)
    summary.to_csv(out / "resumen_patrones.csv")
    pd.DataFrame(diagnostics).to_csv(out / "distancias_y_sensibilidad.csv", index=False)
    pd.DataFrame(example).to_csv(out / "Bauldia_litoralis_Cozumel.csv", index=False)
    print(summary)
    print(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ["mags", "kaiju", "mag-results", "kaiju-results", "out"]:
        parser.add_argument("--" + name, type=Path, required=True)
    compare(**vars(parser.parse_args()))
