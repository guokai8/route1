"""
state_4line_eval.py -- Evaluate Arc Institute STATE (ST-SE-Replogle, Cell 2026)
across ALL FOUR Weissman essential-gene screens (K562, RPE1, HepG2, Jurkat; n=4,058
official held-out predictions from arcinstitute/ST-SE-Replogle).

Computes:
  1. Ceiling compliance (frac pearson_delta > sqrt(rho_hat) + 0.05) and Spearman
     correlations of official Cell-Eval metrics (pearson_delta, overlap_at_N,
     de_spearman_lfc_sig, discrimination_score_cosine) with split-half reliability.
  2. Strict exchangeable split-conformal bounds (30 random splits 40% P / 25% B / 35% T)
     using cross-line priors strictly from the other three Weissman screens on BOTH
     1 - pearson_delta and 1 - overlap_at_N (DEG overlap).
  3. Stratified conformal selection (Mond-select) at pearson_delta > 0.3 and med_P (q = 0.20).

Outputs (results/state_eval/):
  state_4line_diagnostics.csv
  state_4line_bounds.csv
  state_4line_select.csv
  state_summary.txt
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
DATA = ROOT / "data" / "state_replogle"
OUT = ROOT / "results" / "state_eval"
SEED = 20261224
SCREENS = [
    ("K562", "k562", ROOT / "results" / "k562_phase3" / "per_target.csv"),
    ("RPE1", "rpe1", ROOT / "results" / "phase3_rpe1" / "per_target.csv"),
    ("HepG2", "hepg2", ROOT / "results" / "phase3_hepg2" / "per_target.csv"),
    ("Jurkat", "jurkat", ROOT / "results" / "phase3_jurkat" / "per_target.csv"),
]


def eval_one(label: str, ds_key: str, pt_path: pathlib.Path, n_reps: int = 30):
    st_df = pd.read_csv(DATA / f"{ds_key}_results.csv")
    pt_df = pd.read_csv(pt_path)
    df = st_df.merge(
        pt_df[["target", "rho", "n_cells", "basal", "delta_norm", "r_linear", "r_mean"]],
        left_on="perturbation", right_on="target", how="inner",
    )
    df = df[df["rho"].notna() & df["pearson_delta"].notna()].reset_index(drop=True)
    df["ceiling"] = np.sqrt(np.maximum(df["rho"].to_numpy(float), 0.0))
    df["log_cells"] = np.log(np.maximum(df["n_cells"].to_numpy(float), 1.0))
    df["log_eff"] = np.log(np.maximum(df["delta_norm"].to_numpy(float), 1e-12))
    go = cd.go_sets(df["target"])
    df["go_n"] = np.log1p([len(g) for g in go])
    J = cd.go_jaccard(go)
    xf = cd.xline_features(df["target"].tolist(), cd.XLINE_SOURCES[ds_key])
    df = pd.concat([df, xf], axis=1)
    xcols = list(xf.columns)
    xr = [c for c in xcols if c.startswith("x_rho_")]
    st = np.isfinite(df[xr].to_numpy(float)).all(1)

    diag = dict(
        screen=label,
        n_state=len(st_df),
        n_matched=len(df),
        rho_med=float(df["rho"].median()),
        r_state_med=float(df["pearson_delta"].median()),
        r_lin_med=float(df["r_linear"].median()),
        overlap_med=float(df["overlap_at_N"].median()),
        frac_gt_ceil_005=float((df["pearson_delta"] > df["ceiling"] + 0.05).mean()),
        sp_r_rho=float(spearmanr(df["pearson_delta"], df["rho"])[0]),
        sp_ov_rho=float(spearmanr(df["overlap_at_N"], df["rho"])[0]),
        sp_lfc_rho=float(spearmanr(df["de_spearman_lfc_sig"].dropna(), df.loc[df["de_spearman_lfc_sig"].notna(), "rho"])[0]),
        sp_disc_rho=float(spearmanr(df["discrimination_score_cosine"], df["rho"])[0]),
        n_complete=int(st.sum()),
    )

    rng = np.random.default_rng(SEED)
    b_rows, s_rows = [], []
    edges_all = np.quantile(df["rho"], [1 / 3, 2 / 3])
    DES_F = ["basal", "go_n"]
    PRIOR_NO_CELL = ["basal", "go_n", "go_rho", "go_eff"]
    XL_NO_CELL = ["basal", "go_n", "go_rho", "go_eff", *xcols]

    for rep in range(n_reps):
        perm = rng.permutation(len(df))
        nP, nB = int(round(0.40 * len(df))), int(round(0.25 * len(df)))
        P, B, T = np.sort(perm[:nP]), np.sort(perm[nP:nP + nB]), np.sort(perm[nP + nB:])
        others = np.r_[B, T]
        F = {c: df[c].to_numpy(float) for c in ["rho", "basal", "go_n", "log_eff", *xcols]}
        q = np.r_[P, others]
        S = J[np.ix_(q, P)].copy()
        S[np.arange(len(P)), np.arange(len(P))] = -np.inf
        F["go_rho"] = np.full(len(df), np.nan)
        F["go_rho"][q] = cd.knn_mean(S, df["rho"].to_numpy(float)[P])
        F["go_eff"] = np.full(len(df), np.nan)
        F["go_eff"][q] = cd.knn_mean(S, df["log_eff"].to_numpy(float)[P])

        X = lambda cols: np.column_stack([F[c] for c in cols])  # noqa: E731
        cf = lambda Xm, y: c3.crossfit_on_P(Xm, y, P, others)  # noqa: E731
        F["rho_t"] = cf(X(XL_NO_CELL), F["rho"])
        re_P = np.quantile(F["rho"][P], [1 / 3, 2 / 3])
        bB, bT = np.digitize(F["rho"][B], re_P), np.digitize(F["rho"][T], re_P)
        rb = np.digitize(F["rho"][T], edges_all)

        for metric_name, e_vec in [
            ("1-pearson_delta", 1.0 - df["pearson_delta"].to_numpy(float)),
            ("1-overlap_at_N", 1.0 - df["overlap_at_N"].to_numpy(float)),
        ]:
            s_des = np.exp(cf(X(DES_F), np.log(np.maximum(e_vec, 0.0) + 1e-6)))
            s_pri = np.exp(cf(X(PRIOR_NO_CELL), np.log(np.maximum(e_vec, 0.0) + 1e-6)))
            s_xl = np.exp(cf(X(["rho_t", *XL_NO_CELL]), np.log(np.maximum(e_vec, 0.0) + 1e-6)))
            qm = {bb: c3.scp_q((e_vec[B] / s_des[B])[bB == bb]) for bb in range(3)}
            ups = {
                "SCP": np.full(len(T), c3.scp_q(e_vec[B])),
                "NCP-design": s_des[T] * c3.scp_q(e_vec[B] / s_des[B]),
                "NCP-prior": s_pri[T] * c3.scp_q(e_vec[B] / s_pri[B]),
                "NCP-xline": s_xl[T] * c3.scp_q(e_vec[B] / s_xl[B]),
                "Mond-prior": s_xl[T] * c3.strat_q(e_vec[B] / s_xl[B], st[B], st[T]),
                "Rob2-prior": s_xl[T] * c3.strat_q(e_vec[B] / s_xl[B], st[B], st[T], q=lambda s: c3.robust_q(s, 2)),
                "Oracle-Mond": s_des[T] * np.array([qm[bb] for bb in bT]),
            }
            for m, u in ups.items():
                cov = e_vec[T] <= u
                b_rows.append(dict(
                    screen=label, metric=metric_name, rep=rep, method=m,
                    marg=float(cov.mean()),
                    low=float(cov[rb == 0].mean()) if (rb == 0).any() else np.nan,
                    info=float((u < 0.8).mean()),
                    augrc=float(p3.augrc(-u, e_vec[T])),
                ))

        # Selection on pearson_delta (r > 0.3 & med_P, q = 0.20)
        r = df["pearson_delta"].to_numpy(float)
        for thr_name, thr in [("r_gt_0.3", 0.3), ("med_P", float(np.median(r[P])))]:
            good = r[T] > thr
            null_B = r[B] <= thr
            for sname, cols in [("design", DES_F), ("xline", XL_NO_CELL)]:
                mu = cf(X(cols), r)
                sel_p = cs.bh(cs.conformal_p(mu[B], null_B, mu[T]), cs.Q)
                s_rows.append(dict(
                    screen=label, thr=thr_name, rep=rep, method=f"{sname}-pool",
                    fdp=float((~good[sel_p]).mean()) if sel_p.any() else 0.0,
                    power=float((sel_p & good).sum() / max(good.sum(), 1)),
                    n_sel=int(sel_p.sum()),
                ))
                if sname == "xline":
                    sel_m = np.zeros(len(T), bool)
                    for kk in (False, True):
                        mT, mB = st[T] == kk, st[B] == kk
                        if not mT.any():
                            continue
                        p = cs.conformal_p(mu[B][mB], null_B[mB], mu[T][mT]) if mB.sum() >= 20 else cs.conformal_p(mu[B], null_B, mu[T][mT])
                        sel_m[mT] = cs.bh(p, cs.Q)
                    s_rows.append(dict(
                        screen=label, thr=thr_name, rep=rep, method="Mond-select",
                        fdp=float((~good[sel_m]).mean()) if sel_m.any() else 0.0,
                        power=float((sel_m & good).sum() / max(good.sum(), 1)),
                        n_sel=int(sel_m.sum()),
                    ))
    return diag, pd.DataFrame(b_rows), pd.DataFrame(s_rows)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    diags, bs, ss = [], [], []
    for label, dk, pt in SCREENS:
        print(f"Evaluating STATE (ST-SE) on {label}...", flush=True)
        dg, b, s = eval_one(label, dk, pt, n_reps=30)
        diags.append(dg)
        bs.append(b)
        ss.append(s)
    df_d = pd.DataFrame(diags)
    df_b = pd.concat(bs).groupby(["screen", "metric", "method"], sort=False).mean(numeric_only=True).drop(columns=["rep"]).reset_index()
    df_s = pd.concat(ss).groupby(["screen", "thr", "method"], sort=False).mean(numeric_only=True).drop(columns=["rep"]).reset_index()
    df_d.to_csv(OUT / "state_4line_diagnostics.csv", index=False)
    df_b.to_csv(OUT / "state_4line_bounds.csv", index=False)
    df_s.to_csv(OUT / "state_4line_select.csv", index=False)
    txt = (
        "=== Arc Institute STATE (ST-SE-Replogle, Cell 2026) — 4 Weissman cell lines (30 exchangeable splits) ===\n\n"
        "--- Diagnostics ---\n" + df_d.round(3).to_string(index=False) + "\n\n"
        "--- Conformal Bounds (target coverage 0.90) ---\n" + df_b.round(3).to_string(index=False) + "\n\n"
        "--- Conformal Selection on pearson_delta (q = 0.20) ---\n" + df_s.round(3).to_string(index=False) + "\n"
    )
    (OUT / "state_summary.txt").write_text(txt)
    print("\n" + txt)


if __name__ == "__main__":
    main()
