"""
a2_pilot_newcell.py -- Module A2 (Part 1):
True new-cell-line / cross-laboratory pilot scaling curves (NO same-cell-line prior).
Regimes:
  1. k562_gwps_nok562: k562_gwps:rpe1+hepg2+jurkat+hct116_gw+hek293t_gw (no K562 essential prior)
  2. hct116_gw_crosslab: hct116_gw:k562+rpe1+hepg2+jurkat (truly new cell line AND different lab)
Also evaluates stratified conformal selection (Mond-select: BH per prior-availability stratum) vs pooled.
Outputs:
  results/prospective/a2_pilot_newcell.csv
  results/prospective/a2_pilot_newcell.txt
"""
import pathlib
import sys
import warnings

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import c3_bounds as c3  # noqa: E402
import c3_data as cd  # noqa: E402
import c3_select as cs  # noqa: E402
import prospective as pr  # noqa: E402

warnings.filterwarnings("ignore")
OUT = pathlib.Path(__file__).resolve().parents[2] / "results" / "prospective"
N_T = 2000
GRID_P = (250, 500, 1000, 2000, 4000)
GRID_B = (250, 1000)
REGIMES = {
    "k562_gwps_no_k562ess": "k562_gwps:rpe1+hepg2+jurkat+hct116_gw+hek293t_gw",
    "hct116_gw_crosslab": "hct116_gw:k562+rpe1+hepg2+jurkat",
}


def prior_complete_mask(df, xcols):
    xr = [c for c in xcols if c.startswith("x_rho_")]
    return np.isfinite(df[xr].to_numpy(dtype=float)).all(1)


def strat_bh_select(mu_B, null_B, st_B, mu_T, st_T, q=0.2):
    sel = np.zeros(len(mu_T), dtype=bool)
    for k in (False, True):
        mT = st_T == k
        if not mT.any():
            continue
        mB = st_B == k
        if mB.sum() < c3.MIN_STRATUM:
            p = cs.conformal_p(mu_B, null_B, mu_T[mT])
        else:
            p = cs.conformal_p(mu_B[mB], null_B[mB], mu_T[mT])
        sel[mT] = cs.bh(p, q)
    return sel


def one_split(d, g, P, B, T, rng):
    mf = cd.model_features(d, P, np.r_[B, T], "linear", int(rng.integers(1 << 30)))
    F = {c: d.df[c].to_numpy(dtype=float) for c in ["rho", "log_cells", "basal", "go_n", "log_eff", *d.xcols]}
    F.update({c: mf[c].to_numpy(dtype=float) for c in mf.columns})
    _, nocell = c3.xline_f(d.xcols)
    X = lambda cols: np.column_stack([F[c] for c in cols])  # noqa: E731
    others = np.r_[B, T]
    F["rho_t_nocell"] = c3.crossfit_on_P(X(nocell), F["rho"], P, others)
    e, rho = F["e"], F["rho"]
    r = 1.0 - e
    # Scale for NCP-nocell / Mond-prior
    s = np.exp(c3.crossfit_on_P(X(["rho_t_nocell"] + c3.MODEL_F + nocell), np.log(np.maximum(e, 0) + 1e-6), P, others))
    sc_B = e[B] / s[B]
    ups = {
        "SCP": np.full(len(T), c3.scp_q(e[B])),
        "NCP-nocell": s[T] * c3.scp_q(sc_B),
        "Mond-prior": s[T] * c3.strat_q(sc_B, g[B], g[T]),
    }
    tb = np.digitize(rho[T], np.quantile(rho[T], [1 / 3, 2 / 3]))
    row = dict(
        n_P=len(P), n_B=len(B),
        n_T_comp=int(g[T].sum()), n_T_incomp=int((~g[T]).sum()),
        n_B_comp=int(g[B].sum()),
        r_med=float(np.median(r[T])),
        rho_spearman=float(spearmanr(F["rho_t_nocell"][T], rho[T])[0]),
    )
    for k, u in ups.items():
        cov = e[T] <= u
        row[f"{k}|cov"] = float(cov.mean())
        row[f"{k}|low"] = float(cov[tb == 0].mean())
        row[f"{k}|comp"] = float(cov[g[T]].mean()) if g[T].any() else np.nan
        row[f"{k}|incomp"] = float(cov[~g[T]].mean()) if (~g[T]).any() else np.nan
        row[f"{k}|info"] = float(np.mean(u < pr.INFO))

    thr = float(np.median(r[P]))
    good = r[T] > thr
    null_B = r[B] <= thr
    for name, cols in {"model": c3.MODEL_F, "nocell": c3.MODEL_F + nocell}.items():
        mu = c3.crossfit_on_P(X(cols), r, P, others)
        sel_pool = cs.bh(cs.conformal_p(mu[B], null_B, mu[T]), cs.Q)
        row[f"sel_{name}|fdp"] = float((~good[sel_pool]).mean()) if sel_pool.any() else 0.0
        row[f"sel_{name}|power"] = float((sel_pool & good).sum() / max(good.sum(), 1))
        if name == "nocell":
            # Stratum-level FDP of pooled selection
            for sk, sm in [("comp", g[T]), ("incomp", ~g[T])]:
                s_sub = sel_pool & sm
                row[f"sel_pool_{sk}|fdp"] = float((~good[s_sub]).mean()) if s_sub.any() else np.nan
            # Stratified selection (Mond-select)
            sel_m = strat_bh_select(mu[B], null_B, g[B], mu[T], g[T], cs.Q)
            row["sel_mond|fdp"] = float((~good[sel_m]).mean()) if sel_m.any() else 0.0
            row["sel_mond|power"] = float((sel_m & good).sum() / max(good.sum(), 1))
            for sk, sm in [("comp", g[T]), ("incomp", ~g[T])]:
                s_sub = sel_m & sm
                row[f"sel_mond_{sk}|fdp"] = float((~good[s_sub]).mean()) if s_sub.any() else np.nan
    return row


def main(reps=10):
    OUT.mkdir(parents=True, exist_ok=True)
    all_rows = []
    txt_lines = [f"Module A2: True new-cell-line / cross-lab pilot scaling (T={N_T}, reps={reps})"]
    for reg_name, ds in REGIMES.items():
        print(f"\n=== Regime: {reg_name} ({ds}) ===", flush=True)
        d = cd.load(ds)
        g = prior_complete_mask(d.df, d.xcols)
        print(f"  n={len(d.df)}, complete_priors={g.sum()} ({g.mean():.3f})", flush=True)
        rng = np.random.default_rng(20261223)
        reg_rows = []
        n = len(d.df)
        for rep in range(reps):
            perm = rng.permutation(n)
            T, rest = np.sort(perm[:N_T]), perm[N_T:]
            for nB in GRID_B:
                B = np.sort(rest[:nB])
                for nP in GRID_P:
                    P = np.sort(rest[nB:nB + nP])
                    r = dict(regime=reg_name, rep=rep, **one_split(d, g, P, B, T, rng))
                    reg_rows.append(r)
                    all_rows.append(r)
            print(f"  [{reg_name}] rep {rep + 1}/{reps} done", flush=True)
            pd.DataFrame(all_rows).to_csv(OUT / "a2_pilot_newcell.csv", index=False)

        t = pd.DataFrame(reg_rows)
        cols = [c for c in t.columns if c not in ("regime", "rep", "n_P", "n_B")]
        m = t.groupby(["n_B", "n_P"])[cols].mean()
        se = t.groupby(["n_B", "n_P"])[cols].sem()
        txt_lines.append(f"\n### {reg_name} (n={n}, complete={g.mean():.3f})")
        show = [
            "rho_spearman", "r_med",
            "NCP-nocell|comp", "Mond-prior|comp", "Mond-prior|incomp",
            "Mond-prior|low", "Mond-prior|info",
            "sel_model|power", "sel_nocell|power", "sel_pool_incomp|fdp",
            "sel_mond|power", "sel_mond_incomp|fdp", "sel_mond_comp|fdp",
        ]
        for nB in GRID_B:
            txt_lines.append(f"\nn_B = {nB}")
            txt_lines.append(f"{'n_P':>6}" + "".join(f"{c:>16}" for c in show))
            for nP in GRID_P:
                txt_lines.append(
                    f"{nP:>6}" + "".join(f"{m.loc[(nB, nP), c]:>9.3f}±{se.loc[(nB, nP), c]:<6.3f}" for c in show)
                )

    txt = "\n".join(txt_lines) + "\n"
    (OUT / "a2_pilot_newcell.txt").write_text(txt)
    print(txt, flush=True)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 10)
