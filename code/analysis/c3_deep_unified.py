"""
c3_deep_unified.py -- Unified 5-fold deep-model C2/C3 summary for:
  - GEARS K562 (results/gears_k562, data/gears_k562_local, sources=XLINE_SOURCES['k562'])
  - scGPT K562 (results/scgpt_k562, data/gears_k562_local, sources=XLINE_SOURCES['k562'])
  - GEARS RPE1 (results/gears_rpe1, data/gears_rpe1_local, sources=XLINE_SOURCES['rpe1'])
Computes exact 5-fold C2 correlations (all targets & target-in-5000 subset) plus within-fold
exchangeable split conformal bounds (SCP, NCP-model, NCP-xline, Mond-prior, Rob2-xline, Oracle-Mond)
and conformal selection (model-side, xline pooled, xline Mond-select) at r > 0.3, q = 0.2.
Output: results/deep_revision/unified_deep_summary.csv & .txt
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
import k562_phase3_minimal as p3  # noqa: E402

warnings.filterwarnings("ignore")
ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "deep_revision"
MODEL_F = ["gears_unc", "nn_gears", "norm_gears"]


def load_model(res_dir, data_dir, ds_key):
    df = pd.read_csv(res_dir / "per_target.csv")
    df = df[df.r_gears.notna() & df.rho.notna()].reset_index(drop=True)
    df["e"] = 1.0 - df.r_gears
    df["log_cells"] = np.log(df.n_cells)
    go = cd.go_sets(df.pert_gene)
    df["go_n"] = np.log1p([len(g) for g in go])
    b = np.load(data_dir / "obs_bundle.npz", allow_pickle=True)
    D = b["mean"].astype(np.float64) - b["ctrl"]
    idx = {c: i for i, c in enumerate(b["conds"].astype(str))}
    gi = {g: i for i, g in enumerate(b["genes"].astype(str))}
    eff = []
    for c, g in zip(df.cond, df.pert_gene):
        d = D[idx[c]].copy()
        if g in gi:
            d[gi[g]] = 0.0
        eff.append(np.log(max(float(np.linalg.norm(d)), 1e-12)))
    df["log_eff"] = eff
    xf = cd.xline_features(df.pert_gene.tolist(), cd.XLINE_SOURCES[ds_key])
    return pd.concat([df, xf], axis=1), cd.go_jaccard(go), list(xf.columns)


def eval_one(label, res_dir, data_dir, ds_key, reps=20):
    df, J, xcols = load_model(res_dir, data_dir, ds_key)
    xr = [c for c in xcols if c.startswith("x_rho_")]
    st = np.isfinite(df[xr].to_numpy(dtype=float)).all(1)
    # C2 full 5-fold diagnostics
    ok_sub = df.rho > 0.1
    ok_lin = df.r_linear.notna() & ok_sub if "r_linear" in df else ok_sub
    c2 = dict(
        model=label, screen=ds_key, n=len(df), n_lin_overlap=int(ok_lin.sum()),
        rho_med=float(df.rho.median()), r_med=float(df.r_gears.median()),
        r_med_lin_overlap=float(df.loc[ok_lin, "r_gears"].median()) if ok_lin.any() else np.nan,
        spearman_r_rho=float(spearmanr(df.r_gears, df.rho)[0]),
        spearman_r_rho_lin_overlap=float(spearmanr(df.loc[ok_lin, "r_gears"], df.loc[ok_lin, "rho"])[0]) if ok_lin.any() else np.nan,
        spearman_unc_r=float(spearmanr(df.loc[ok_sub, "gears_unc"], df.loc[ok_sub, "r_gears"])[0]),
        spearman_nn_r=float(spearmanr(df.loc[ok_sub, "nn_gears"], df.loc[ok_sub, "r_gears"])[0]),
        augrc_unc=float(p3.augrc(df.loc[ok_sub, "gears_unc"], 1 - df.loc[ok_sub, "r_gears"])),
        augrc_rho=float(p3.augrc(df.loc[ok_sub, "rho"], 1 - df.loc[ok_sub, "r_gears"])),
        augrc_rand=float(np.mean([p3.augrc(np.random.default_rng(i).random(ok_sub.sum()), 1 - df.loc[ok_sub, "r_gears"]) for i in range(20)])),
    )

    rng = np.random.default_rng(20261127)
    res_b = []
    res_s = []
    for f in sorted(df.fold.unique()):
        for _ in range(reps):
            P = np.where(df.fold != f)[0]
            te = np.where(df.fold == f)[0]
            perm = rng.permutation(te)
            B, T = perm[: len(te) // 2], perm[len(te) // 2:]
            others = np.r_[B, T]
            F = {c: df[c].to_numpy(dtype=float) for c in ["e", "rho", "log_cells", "basal", "go_n", *MODEL_F, *xcols]}
            q = np.r_[P, others]
            S = J[np.ix_(q, P)].copy()
            S[np.arange(len(P)), np.arange(len(P))] = -np.inf
            for k, v in [("go_rho", df.rho.to_numpy()), ("go_eff", df.log_eff.to_numpy())]:
                F[k] = np.full(len(df), np.nan)
                F[k][q] = cd.knn_mean(S, v[P])
            X = lambda cols: np.column_stack([F[c] for c in cols])  # noqa: E731
            cf = lambda Xm, y, **kw: c3.crossfit_on_P(Xm, y, P, others, **kw)  # noqa: E731
            prior = ["log_cells", "basal", "go_n", "go_rho", "go_eff", *xcols]
            F["rho_t"] = cf(X(prior), F["rho"])
            e = F["e"]
            s_mod = np.exp(cf(X(MODEL_F), np.log(np.maximum(e, 0) + 1e-6)))
            s_xl = np.exp(cf(X(["rho_t", *MODEL_F, *prior]), np.log(np.maximum(e, 0) + 1e-6)))
            edges = np.quantile(F["rho"][P], [1 / 3, 2 / 3])
            bB, bT = np.digitize(F["rho"][B], edges), np.digitize(F["rho"][T], edges)
            qm = {bb: c3.scp_q((e[B] / s_mod[B])[bB == bb]) for bb in range(3)}
            ups = {
                "SCP": np.full(len(T), c3.scp_q(e[B])),
                "NCP-model": s_mod[T] * c3.scp_q(e[B] / s_mod[B]),
                "NCP-xline": s_xl[T] * c3.scp_q(e[B] / s_xl[B]),
                "Mond-prior": s_xl[T] * c3.strat_q(e[B] / s_xl[B], st[B], st[T]),
                "Rob2-xline": s_xl[T] * c3.robust_q(e[B] / s_xl[B], 2),
                "Oracle-Mond": s_mod[T] * np.array([qm[bb] for bb in bT]),
            }
            rb = np.digitize(F["rho"][T], np.quantile(df.rho, [1 / 3, 2 / 3]))
            for m, u in ups.items():
                cov = e[T] <= u
                res_b.append(dict(
                    model=label, method=m,
                    marg=float(cov.mean()),
                    low=float(cov[rb == 0].mean()) if (rb == 0).any() else np.nan,
                    med_u=float(np.median(u[np.isfinite(u)])),
                    info=float((u < 0.8).mean()),
                    augrc=float(p3.augrc(-u, e[T])),
                ))
            r = 1.0 - e
            good = r[T] > cs.C_GOOD
            null_B = r[B] <= cs.C_GOOD
            for sname, cols in [("model", MODEL_F), ("xline", [*MODEL_F, *prior])]:
                mu = cf(X(cols), r)
                sel_p = cs.bh(cs.conformal_p(mu[B], null_B, mu[T]), cs.Q)
                res_s.append(dict(model=label, method=f"{sname}-pool",
                                  fdp=float((~good[sel_p]).mean()) if sel_p.any() else 0.0,
                                  power=float((sel_p & good).sum() / max(good.sum(), 1)),
                                  n_sel=int(sel_p.sum())))
                if sname == "xline":
                    sel_m = np.zeros(len(T), bool)
                    for kk in (False, True):
                        mT, mB = st[T] == kk, st[B] == kk
                        if not mT.any():
                            continue
                        p = cs.conformal_p(mu[B][mB], null_B[mB], mu[T][mT]) if mB.sum() >= 20 else cs.conformal_p(mu[B], null_B, mu[T][mT])
                        sel_m[mT] = cs.bh(p, cs.Q)
                    res_s.append(dict(model=label, method="xline-mond",
                                      fdp=float((~good[sel_m]).mean()) if sel_m.any() else 0.0,
                                      power=float((sel_m & good).sum() / max(good.sum(), 1)),
                                      n_sel=int(sel_m.sum())))
    return c2, res_b, res_s


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    jobs = [
        ("GEARS (K562)", ROOT / "results" / "gears_k562", ROOT / "data" / "gears_k562_local", "k562"),
        ("scGPT (K562)", ROOT / "results" / "scgpt_k562", ROOT / "data" / "gears_k562_local", "k562"),
        ("GEARS (RPE1)", ROOT / "results" / "gears_rpe1", ROOT / "data" / "gears_rpe1_local", "rpe1"),
    ]
    c2_all, b_all, s_all = [], [], []
    for lab, rd, dd, dk in jobs:
        if not (rd / "per_target.csv").exists():
            print(f"SKIP missing {rd / 'per_target.csv'}")
            continue
        print(f"Evaluating {lab}...", flush=True)
        c2, rb, rs = eval_one(lab, rd, dd, dk, reps=20)
        c2_all.append(c2)
        b_all.extend(rb)
        s_all.extend(rs)
    df_c2 = pd.DataFrame(c2_all)
    df_b = pd.DataFrame(b_all).groupby(["model", "method"], sort=False).mean(numeric_only=True).reset_index()
    df_s = pd.DataFrame(s_all).groupby(["model", "method"], sort=False).mean(numeric_only=True).reset_index()
    df_c2.to_csv(OUT / "unified_deep_c2.csv", index=False)
    df_b.to_csv(OUT / "unified_deep_bounds.csv", index=False)
    df_s.to_csv(OUT / "unified_deep_select.csv", index=False)
    txt = "=== C2 Diagnostics (5-fold) ===\n" + df_c2.to_string(index=False) + "\n\n=== Conformal Bounds ===\n" + df_b.to_string(index=False) + "\n\n=== Conformal Selection (r > 0.3, q = 0.2) ===\n" + df_s.to_string(index=False) + "\n"
    (OUT / "unified_deep_summary.txt").write_text(txt)
    print(txt)


if __name__ == "__main__":
    main()
