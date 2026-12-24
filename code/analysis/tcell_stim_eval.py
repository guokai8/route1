"""
tcell_stim_eval.py -- Post-hoc positive-control companion evaluation on 4-donor
donor-disjoint Zhu et al. (2026) primary human CD4+ T cells (Stim48hr primary,
plus Stim8hr and Rest for direct comparison). Zero T-cell priors (6 cancer CRISPRi
priors only), using exact c3_bounds / c3_data / c3_select machinery.

Outputs:
  results/prospective_tcell/tcell_4donor_conditions.csv
  results/prospective_tcell/tcell_stim48hr_30splits.csv
  results/prospective_tcell/tcell_stim48hr_summary.txt
"""
import json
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
DATA = ROOT / "data" / "zhu2026" / "extract_4donor"
OUT = ROOT / "results" / "prospective_tcell"
CANCER_SOURCES = ["k562", "rpe1", "hepg2", "jurkat", "hct116_gw", "hek293t_gw"]
SEED = 20261224


def load_cond(cond: str) -> tuple[cd.Data, np.ndarray]:
    z = np.load(DATA / f"tcell_4donor_{cond}.npz", allow_pickle=True)
    genes = z["panel_genes"].astype(str)
    targets = z["targets"].astype(str)
    H0 = z["H0"].astype(np.float64)
    H1 = z["H1"].astype(np.float64)
    D = z["D"].astype(np.float64)
    ctrl = 0.5 * (z["ctrl0"].astype(np.float64) + z["ctrl1"].astype(np.float64))
    n0 = z["N0"].astype(np.int64)
    n1 = z["N1"].astype(np.int64)
    rho = z["rho_donor"].astype(np.float64)
    g2i = {g: i for i, g in enumerate(genes)}
    gidx = np.array([g2i[t] for t in targets], dtype=np.int64)
    n, nG = D.shape
    mask = np.ones((n, nG), dtype=bool)
    mask[np.arange(n), gidx] = False
    eff = np.sqrt(np.sum(np.where(mask, D, 0.0) ** 2, axis=1))
    df = pd.DataFrame({
        "target": targets,
        "gene_idx": gidx,
        "n_cells": n0 + n1,
        "n0": n0,
        "n1": n1,
        "log_cells": np.log(n0 + n1),
        "basal": ctrl[gidx],
        "rho": rho,
        "delta_norm": eff,
        "log_eff": np.log(np.maximum(eff, 1e-12)),
    })
    go = cd.go_sets(df["target"])
    df["go_n"] = np.log1p([len(g) for g in go])
    xf = cd.xline_features(df["target"].tolist(), CANCER_SOURCES)
    df = pd.concat([df, xf], axis=1)
    ok = df["rho"].notna().to_numpy()
    df = df[ok].reset_index(drop=True)
    D, H0, H1, mask = D[ok], H0[ok], H1[ok], mask[ok]
    go_kept = tuple(go[i] for i in np.where(ok)[0])
    J = cd.go_jaccard(list(go_kept))
    ntc_rho = z["ntc_rho_donor"].astype(np.float64)
    return cd.Data(
        name=f"tcell4d_{cond}",
        xcols=tuple(xf.columns),
        df=df,
        D=D,
        H0=H0,
        H1=H1,
        mask=mask,
        baseline=ctrl,
        J=J,
        go=go_kept,
    ), ntc_rho


def eval_splits(d: cd.Data, n_reps: int = 30, seed: int = SEED):
    rng = np.random.default_rng(seed)
    n = len(d.df)
    xr = [c for c in d.xcols if c.startswith("x_rho_")]
    st = np.isfinite(d.df[xr].to_numpy(dtype=float)).all(1)
    _, nocell = c3.xline_f(d.xcols)
    rows_b, rows_s, rows_meta = [], [], []
    edges_all = np.quantile(d.df["rho"], [1 / 3, 2 / 3])

    for rep in range(n_reps):
        perm = rng.permutation(n)
        nP, nB = int(round(0.40 * n)), int(round(0.25 * n))
        P, B, T = np.sort(perm[:nP]), np.sort(perm[nP:nP + nB]), np.sort(perm[nP + nB:])
        others = np.r_[B, T]
        mf = cd.model_features(d, P, others, "linear", seed + rep)
        F = {c: d.df[c].to_numpy(dtype=float) for c in ["rho", "log_cells", "basal", "go_n", "log_eff", *d.xcols]}
        F.update({c: mf[c].to_numpy(dtype=float) for c in mf.columns})
        X = lambda cols: np.column_stack([F[c] for c in cols])  # noqa: E731
        cf = lambda Xm, y: c3.crossfit_on_P(Xm, y, P, others)  # noqa: E731

        rt = cf(X(nocell), F["rho"])
        F["rho_t_nocell"] = rt
        e = F["e"]
        r = 1.0 - e
        s_mod = np.exp(cf(X(c3.MODEL_F), np.log(np.maximum(e, 0) + 1e-6)))
        s_nc = np.exp(cf(X(["rho_t_nocell", *c3.MODEL_F, *nocell]), np.log(np.maximum(e, 0) + 1e-6)))

        # Oracle Mondrian within tertiles of measured rho
        re_P = np.quantile(F["rho"][P], [1 / 3, 2 / 3])
        bB, bT = np.digitize(F["rho"][B], re_P), np.digitize(F["rho"][T], re_P)
        qm = {bb: c3.scp_q((e[B] / s_mod[B])[bB == bb]) for bb in range(3)}

        ups = {
            "SCP": np.full(len(T), c3.scp_q(e[B])),
            "NCP-model": s_mod[T] * c3.scp_q(e[B] / s_mod[B]),
            "NCP-nocell": s_nc[T] * c3.scp_q(e[B] / s_nc[B]),
            "Mond-prior": s_nc[T] * c3.strat_q(e[B] / s_nc[B], st[B], st[T]),
            "Rob2-prior": s_nc[T] * c3.strat_q(e[B] / s_nc[B], st[B], st[T], q=lambda s: c3.robust_q(s, 2)),
            "Oracle-Mond": s_mod[T] * np.array([qm[bb] for bb in bT]),
        }
        rb = np.digitize(F["rho"][T], edges_all)
        rows_meta.append(dict(
            rep=rep,
            rho_s_pred=float(spearmanr(rt[T], F["rho"][T])[0]),
            rho_s_pred_comp=float(spearmanr(rt[T][st[T]], F["rho"][T][st[T]])[0]) if st[T].sum() > 10 else np.nan,
            rho_s_r_rho=float(spearmanr(r[T], F["rho"][T])[0]),
            r_med=float(np.median(r[T])),
            n_P=len(P), n_B=len(B), n_T=len(T), n_comp_T=int(st[T].sum()),
        ))
        for m, u in ups.items():
            cov = e[T] <= u
            rows_b.append(dict(
                rep=rep, method=m,
                marg=float(cov.mean()),
                low=float(cov[rb == 0].mean()) if (rb == 0).any() else np.nan,
                comp=float(cov[st[T]].mean()) if st[T].any() else np.nan,
                incomp=float(cov[~st[T]].mean()) if (~st[T]).any() else np.nan,
                info=float((u < 0.8).mean()),
                augrc=float(p3.augrc(-u, e[T])),
            ))

        # Selection at BOTH training-pool median r AND fixed r > 0.3
        for thr_name, thr in [("med_P", float(np.median(r[P]))), ("r_gt_0.3", 0.3)]:
            good = r[T] > thr
            null_B = r[B] <= thr
            for sname, cols in [("model", c3.MODEL_F), ("nocell", [*c3.MODEL_F, *nocell])]:
                mu = cf(X(cols), r)
                sel_p = cs.bh(cs.conformal_p(mu[B], null_B, mu[T]), cs.Q)
                rows_s.append(dict(
                    rep=rep, thr=thr_name, thr_val=thr, method=f"{sname}-pool",
                    fdp=float((~good[sel_p]).mean()) if sel_p.any() else 0.0,
                    power=float((sel_p & good).sum() / max(good.sum(), 1)),
                    fdp_comp=float((~good[sel_p & st[T]]).mean()) if (sel_p & st[T]).any() else 0.0,
                    fdp_incomp=float((~good[sel_p & ~st[T]]).mean()) if (sel_p & ~st[T]).any() else 0.0,
                    n_sel=int(sel_p.sum()),
                ))
                if sname == "nocell":
                    sel_m = np.zeros(len(T), dtype=bool)
                    for kk in (False, True):
                        mT, mB = st[T] == kk, st[B] == kk
                        if not mT.any():
                            continue
                        p = cs.conformal_p(mu[B][mB], null_B[mB], mu[T][mT]) if mB.sum() >= 20 else cs.conformal_p(mu[B], null_B, mu[T][mT])
                        sel_m[mT] = cs.bh(p, cs.Q)
                    rows_s.append(dict(
                        rep=rep, thr=thr_name, thr_val=thr, method="Mond-select",
                        fdp=float((~good[sel_m]).mean()) if sel_m.any() else 0.0,
                        power=float((sel_m & good).sum() / max(good.sum(), 1)),
                        fdp_comp=float((~good[sel_m & st[T]]).mean()) if (sel_m & st[T]).any() else 0.0,
                        fdp_incomp=float((~good[sel_m & ~st[T]]).mean()) if (sel_m & ~st[T]).any() else 0.0,
                        n_sel=int(sel_m.sum()),
                    ))
    return pd.DataFrame(rows_meta), pd.DataFrame(rows_b), pd.DataFrame(rows_s)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    meta_json = json.loads((DATA / "tcell_4donor_meta.json").read_text())
    cond_rows = []
    txt_parts = [
        "=== Post-hoc positive-control companion: Zhu et al. (2026) 4-donor donor-disjoint primary CD4+ T cells ===",
        f"Half0 donors: {meta_json['half0_donors']} | Half1 donors: {meta_json['half1_donors']}",
        "Note: Strictly post-hoc companion (NOT pre-registered; resting D1 commit 50ca2f6 remains unchanged).\n",
    ]
    for cond in ["Rest", "Stim8hr", "Stim48hr"]:
        if not (DATA / f"tcell_4donor_{cond}.npz").exists():
            continue
        print(f"Evaluating {cond}...", flush=True)
        d, ntc_rho = load_cond(cond)
        n_reps = 30 if cond == "Stim48hr" else 10
        dm, db, ds = eval_splits(d, n_reps=n_reps, seed=SEED)
        st = np.isfinite(d.df[[c for c in d.xcols if c.startswith("x_rho_")]].to_numpy(float)).all(1)
        bm = db.groupby("method", sort=False).mean(numeric_only=True)
        sm = ds[ds.thr == "med_P"].groupby("method", sort=False).mean(numeric_only=True)
        sm03 = ds[ds.thr == "r_gt_0.3"].groupby("method", sort=False).mean(numeric_only=True)
        cond_rows.append(dict(
            condition=cond,
            n_reps=n_reps,
            n_targets=len(d.df),
            n_complete=int(st.sum()),
            ntc_rho_med=float(np.nanmedian(ntc_rho)),
            ntc_rho_ge05=float(np.nanmean(ntc_rho >= 0.5)),
            tgt_rho_med=float(d.df["rho"].median()),
            tgt_rho_ge05=float((d.df["rho"] >= 0.5).mean()),
            rho_s_pred=float(dm["rho_s_pred"].mean()),
            rho_s_pred_comp=float(dm["rho_s_pred_comp"].mean()),
            rho_s_r_rho=float(dm["rho_s_r_rho"].mean()),
            r_med=float(dm["r_med"].mean()),
            scp_low=float(bm.loc["SCP", "low"]),
            mond_marg=float(bm.loc["Mond-prior", "marg"]),
            mond_low=float(bm.loc["Mond-prior", "low"]),
            mond_comp=float(bm.loc["Mond-prior", "comp"]),
            mond_incomp=float(bm.loc["Mond-prior", "incomp"]),
            mond_info=float(bm.loc["Mond-prior", "info"]),
            ncp_comp=float(bm.loc["NCP-nocell", "comp"]),
            ncp_incomp=float(bm.loc["NCP-nocell", "incomp"]),
            sel_mod_pow=float(sm.loc["model-pool", "power"]),
            sel_mond_pow=float(sm.loc["Mond-select", "power"]),
            sel_mond_fdp=float(sm.loc["Mond-select", "fdp"]),
            sel_pool_incomp_fdp=float(sm.loc["nocell-pool", "fdp_incomp"]),
            sel_mond_incomp_fdp=float(sm.loc["Mond-select", "fdp_incomp"]),
            sel03_mod_pow=float(sm03.loc["model-pool", "power"]),
            sel03_mond_pow=float(sm03.loc["Mond-select", "power"]),
            sel03_mond_fdp=float(sm03.loc["Mond-select", "fdp"]),
        ))
        txt_parts.append(f"--- {cond} ({n_reps} splits; n={len(d.df)}, complete={int(st.sum())}) ---")
        txt_parts.append(f"NTC null median={np.nanmedian(ntc_rho):.3f} (>=0.5: {np.nanmean(ntc_rho>=0.5):.3f}) | Target median={d.df['rho'].median():.3f} (>=0.5: {(d.df['rho']>=0.5).mean():.3f})")
        txt_parts.append(f"rho_s(rho_t, rho_hat)={dm['rho_s_pred'].mean():.3f} (comp={dm['rho_s_pred_comp'].mean():.3f}) | rho_s(r, rho_hat)={dm['rho_s_r_rho'].mean():.3f} | r_med={dm['r_med'].mean():.3f}")
        txt_parts.append("Bounds:\n" + bm.drop(columns=["rep"]).round(3).to_string())
        txt_parts.append("Selection (thr=med_P, q=0.20):\n" + sm.drop(columns=["rep"]).round(3).to_string())
        txt_parts.append("Selection (thr=0.30, q=0.20):\n" + sm03.drop(columns=["rep"]).round(3).to_string() + "\n")
        if cond == "Stim48hr":
            db_save = db.assign(kind="bounds")
            ds_save = ds.assign(kind="select")
            pd.concat([db_save, ds_save], ignore_index=True).to_csv(OUT / "tcell_stim48hr_30splits.csv", index=False)

    df_cond = pd.DataFrame(cond_rows)
    df_cond.to_csv(OUT / "tcell_4donor_conditions.csv", index=False)
    summary = "\n".join(txt_parts) + "\n"
    (OUT / "tcell_stim48hr_summary.txt").write_text(summary)
    print(summary)


if __name__ == "__main__":
    main()
