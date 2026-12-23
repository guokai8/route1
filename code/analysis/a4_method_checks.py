"""
a4_method_checks.py -- Module A4: Four methodological hardening analyses.
1. centred r_c artifact diagnosis & orthogonalization fix (y_perp = y - <y, u> u, u = y_bar / ||y_bar||).
2. Cross-experiment ceiling refinement: 6 expected-r bins, fitness/cell-count residual correlation,
   and common-essential vs K562-only essentiality check in HCT116/HEK293T.
3. Scale-invariant non-Pearson error metrics (normalized MSE & cosine distance) on 6 panel screens.
4. Prior-stratified conformal selection (Mond-select) fixing the prior-poor FDP inflation on GW screens.
Outputs:
  results/c3/a4_centered_ortho.csv
  results/c3/a4_centered_ortho_select.csv
  results/ceiling/a4_crossexp_binned.csv
  results/ceiling/a4_crossexp_confound.txt
  results/c3/a4_scale_invariant_err.csv
  results/prospective/a4_stratified_selection.csv
  results/c3/a4_summary.txt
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
import ceiling_crossexp as ce  # noqa: E402
import k562_phase3_minimal as p3  # noqa: E402
import prospective as pr  # noqa: E402

warnings.filterwarnings("ignore")
ROOT = pathlib.Path(__file__).resolve().parents[2]
RES_C3 = ROOT / "results" / "c3"
RES_CEIL = ROOT / "results" / "ceiling"
RES_PRO = ROOT / "results" / "prospective"


def ortho_proj(A, u):
    """Project out unit vector u row-wise without injecting -mean into zero vectors."""
    return A - (A @ u)[:, None] * u[None, :]


def row_nmse(pred, obs, mask):
    out = np.empty(len(obs))
    for i in range(len(obs)):
        p, o = pred[i][mask[i]], obs[i][mask[i]]
        den = float(o @ o)
        diff = p - o
        out[i] = float(diff @ diff) / max(den, 1e-12)
    return out


def row_cos_err(pred, obs, mask):
    out = np.empty(len(obs))
    for i in range(len(obs)):
        p, o = pred[i][mask[i]], obs[i][mask[i]]
        den = np.sqrt(float(p @ p) * float(o @ o))
        out[i] = 1.0 - (float(p @ o) / den if den > 0 else 0.0)
    return out


def part1_centered_vs_ortho():
    print("\n=== Part 1: Centred r_c artifact vs orthogonalized y_perp ===", flush=True)
    screens = ["k562", "rpe1", "k562_gwps", "hct116_gw", "hek293t_gw"]
    rows = []
    sel_rows = []
    for ds in screens:
        d = cd.load(ds)
        n = len(d.df)
        rng = np.random.default_rng(20261223)
        folds = np.array_split(rng.permutation(n), 5)
        pred = np.zeros_like(d.D)
        pred_mean = np.zeros_like(d.D)
        pred_c = np.zeros_like(d.D)
        obs_c = np.zeros_like(d.D)
        pred_p = np.zeros_like(d.D)
        obs_p = np.zeros_like(d.D)
        H0_c = np.zeros_like(d.H0)
        H1_c = np.zeros_like(d.H1)
        H0_p = np.zeros_like(d.H0)
        H1_p = np.zeros_like(d.H1)
        pred_c_resp = np.zeros_like(d.D)
        obs_c_resp = np.zeros_like(d.D)
        gi = d.df.gene_idx.to_numpy()
        rho_raw = d.df.rho.to_numpy()
        for f_idx in folds:
            tr = np.setdiff1d(np.arange(n), f_idx)
            G, W, b = p3.fit_linear(d.D[tr], gi[tr], d.baseline)
            pr_te = (G @ W @ G[gi[f_idx]].T).T + b
            pred[f_idx] = pr_te
            pred_mean[f_idx] = b
            # Global mean subtraction (old r_c)
            pred_c[f_idx] = pr_te - b
            obs_c[f_idx] = d.D[f_idx] - b
            b0, b1 = d.H0[tr].mean(0), d.H1[tr].mean(0)
            H0_c[f_idx] = d.H0[f_idx] - b0
            H1_c[f_idx] = d.H1[f_idx] - b1
            # Mean subtraction using only responding training targets (rho > 0.1)
            tr_r = tr[rho_raw[tr] > 0.1]
            br = d.D[tr_r].mean(0) if len(tr_r) >= 20 else b
            pred_c_resp[f_idx] = pr_te - br
            obs_c_resp[f_idx] = d.D[f_idx] - br
            # Projection orthogonalization onto complement of b
            u = b / max(np.linalg.norm(b), 1e-12)
            pred_p[f_idx] = ortho_proj(pr_te, u)
            obs_p[f_idx] = ortho_proj(d.D[f_idx], u)
            u0 = b0 / max(np.linalg.norm(b0), 1e-12)
            u1 = b1 / max(np.linalg.norm(b1), 1e-12)
            H0_p[f_idx] = ortho_proj(d.H0[f_idx], u0)
            H1_p[f_idx] = ortho_proj(d.H1[f_idx], u1)

        r_raw = p3.rowcorr(pred, d.D, d.mask)
        r_c = p3.rowcorr(pred_c, obs_c, d.mask)
        r_c_resp = p3.rowcorr(pred_c_resp, obs_c_resp, d.mask)
        r_p = p3.rowcorr(pred_p, obs_p, d.mask)
        r_p_mean = p3.rowcorr(ortho_proj(pred_mean, d.D.mean(0) / np.linalg.norm(d.D.mean(0))), obs_p, d.mask)
        rho_c = p3.sb(p3.rowcorr(H0_c, H1_c, d.mask))
        rho_p = p3.sb(p3.rowcorr(H0_p, H1_p, d.mask))

        # Check silent (rho_raw <= 0.1) vs responding (rho_raw > 0.1) separately!
        for sub_name, sub_m in [("all", np.ones(n, bool)), ("silent_rho_le_0.1", rho_raw <= 0.1), ("resp_rho_gt_0.1", rho_raw > 0.1)]:
            for met_name, rr, rhh in [
                ("raw_r", r_raw, rho_raw),
                ("centred_rc", r_c, rho_c),
                ("centred_rc_respmean", r_c_resp, rho_c),
                ("ortho_yperp", r_p, rho_p),
            ]:
                if not sub_m.any():
                    continue
                ce_sub = np.sqrt(np.clip(rhh[sub_m], 0.0, 1.0))
                rows.append(dict(
                    screen=ds, subset=sub_name, metric=met_name, n=int(sub_m.sum()),
                    rho_gt_01=float((rhh[sub_m] > 0.1).mean()),
                    ceil_gt_05=float((ce_sub > 0.5).mean()),
                    ceil_med=float(np.median(ce_sub)),
                    r_med=float(np.median(rr[sub_m])),
                    r_gt_ceil_005=float((rr[sub_m] > ce_sub + 0.05).mean()),
                    spearman_r_rho=float(spearmanr(rr[sub_m], rhh[sub_m])[0]) if sub_m.sum() > 10 else np.nan,
                ))
        print(f"  {ds}: silent n={(rho_raw<=0.1).sum()} | raw rho>0.1=0.00 r_med={np.median(r_raw[rho_raw<=0.1]):.3f} "
              f"| centred rho>0.1={(rho_c[rho_raw<=0.1]>0.1).mean():.3f} r_med={np.median(r_c[rho_raw<=0.1]):.3f} "
              f"| ortho rho>0.1={(rho_p[rho_raw<=0.1]>0.1).mean():.3f} r_med={np.median(r_p[rho_raw<=0.1]):.3f}", flush=True)

        # Conformal selection check on panel screens for centred vs ortho (15 random splits)
        if ds in ("k562", "rpe1"):
            _, nocell = c3.xline_f(d.xcols)
            for rep in range(15):
                P, B, T = c3.split(rng, d.df, "random")
                G, W, b = p3.fit_linear(d.D[P], gi[P], d.baseline)
                BT = np.r_[B, T]
                pr_bt = (G @ W @ G[gi[BT]].T).T + b
                u = b / max(np.linalg.norm(b), 1e-12)
                # Compute errors on P via 5-fold CF
                p_rc = np.zeros(n)
                p_rp = np.zeros(n)
                p_rc[BT] = p3.rowcorr(pr_bt - b, d.D[BT] - b, d.mask[BT])
                p_rp[BT] = p3.rowcorr(ortho_proj(pr_bt, u), ortho_proj(d.D[BT], u), d.mask[BT])
                for pf in np.array_split(rng.permutation(P), 5):
                    tr = np.setdiff1d(P, pf)
                    Gp, Wp, bp = p3.fit_linear(d.D[tr], gi[tr], d.baseline)
                    pp = (Gp @ Wp @ Gp[gi[pf]].T).T + bp
                    up = bp / max(np.linalg.norm(bp), 1e-12)
                    p_rc[pf] = p3.rowcorr(pp - bp, d.D[pf] - bp, d.mask[pf])
                    p_rp[pf] = p3.rowcorr(ortho_proj(pp, up), ortho_proj(d.D[pf], up), d.mask[pf])
                mf = cd.model_features(d, P, BT, "linear", 100 + rep)
                F = {c: d.df[c].to_numpy(dtype=float) for c in ["rho", "log_cells", "basal", "go_n", *d.xcols]}
                F.update({c: mf[c].to_numpy(dtype=float) for c in mf.columns})
                for tname, rr in [("centred_rc", p_rc), ("ortho_yperp", p_rp)]:
                    thr = float(np.median(rr[P]))
                    good = rr[T] > thr
                    for ftag, cols in [("model", c3.MODEL_F), ("nocell", c3.MODEL_F + nocell)]:
                        Xm = np.column_stack([F[c] for c in cols])
                        mu = c3.crossfit_on_P(Xm, rr, P, BT)
                        sel = cs.bh(cs.conformal_p(mu[B], rr[B] <= thr, mu[T]), cs.Q)
                        sel_rows.append(dict(
                            screen=ds, rep=rep, target=tname, features=ftag,
                            fdp=float((~good[sel]).mean()) if sel.any() else 0.0,
                            power=float((sel & good).sum() / max(good.sum(), 1)),
                        ))

    pd.DataFrame(rows).to_csv(RES_C3 / "a4_centered_ortho.csv", index=False)
    pd.DataFrame(sel_rows).to_csv(RES_C3 / "a4_centered_ortho_select.csv", index=False)
    return rows, sel_rows


def part2_crossexp_refined():
    print("\n=== Part 2: Cross-experiment ceiling binned & confounding checks ===", flush=True)
    # Reuse ceiling_crossexp outputs + raw agg cell counts / knockdown
    ce_csv = RES_CEIL / "crossexp.csv"
    if not ce_csv.exists():
        ce.main()
    t = pd.read_csv(ce_csv)
    raw_t = t[t.version == "raw"].copy()

    # Load cell counts & knockdown from class/phase3 files
    ess_p3 = pd.read_csv(ROOT / "results" / "k562_phase3" / "per_target.csv")[["target", "n_cells"]].rename(columns={"n_cells": "n_cells_ess"})
    gw_cls = pd.read_csv(RES_CEIL / "classes_k562_gw.csv")[["target", "n_cells", "knockdown"]].rename(columns={"n_cells": "n_cells_gw"})
    m = raw_t.merge(ess_p3, on="target", how="left").merge(gw_cls, on="target", how="left")
    m["resid"] = m["r_cross"] - m["expected"]

    # Binned stats
    bins = [-0.01, 0.1, 0.2, 0.4, 0.6, 0.8, 1.01]
    labels = ["[0, 0.1]", "(0.1, 0.2]", "(0.2, 0.4]", "(0.4, 0.6]", "(0.6, 0.8]", "(0.8, 1.0]"]
    m["bin"] = pd.cut(m["expected"], bins=bins, labels=labels)
    brows = []
    for lab in labels:
        sub = m[m["bin"] == lab]
        if len(sub) < 5:
            continue
        x, y = sub.expected.to_numpy(), sub.r_cross.to_numpy()
        slope, intercept = np.polyfit(x, y, 1) if np.std(x) > 1e-9 else (np.nan, float(np.mean(y)))
        pr_r = float(np.corrcoef(x, y)[0, 1]) if np.std(x) > 1e-9 else np.nan
        brows.append(dict(
            bin=lab, n=int(len(sub)), exp_mean=float(x.mean()), obs_mean=float(y.mean()),
            bias_mean=float((y - x).mean()), slope=float(slope), intercept=float(intercept),
            pearson=pr_r, frac_gt_exp_005=float((y > x + 0.05).mean()),
        ))
    # Overall
    x, y = m.expected.to_numpy(), m.r_cross.to_numpy()
    sl, ic = np.polyfit(x, y, 1)
    brows.append(dict(
        bin="ALL", n=int(len(m)), exp_mean=float(x.mean()), obs_mean=float(y.mean()),
        bias_mean=float((y - x).mean()), slope=float(sl), intercept=float(ic),
        pearson=float(np.corrcoef(x, y)[0, 1]), frac_gt_exp_005=float((y > x + 0.05).mean()),
    ))
    pd.DataFrame(brows).to_csv(RES_CEIL / "a4_crossexp_binned.csv", index=False)

    # Confounding correlations with fitness/cell counts & knockdown
    lines = ["Cross-experiment ceiling confounding & essentiality checks (n=1,845 shared K562 targets)"]
    for col in ("n_cells_ess", "n_cells_gw", "knockdown"):
        ok = m[col].notna() & m["resid"].notna()
        rs, pv = spearmanr(m.loc[ok, col], m.loc[ok, "resid"])
        lines.append(f"  Spearman(resid, {col}) = {rs:.4f} (p={pv:.2e}, n={ok.sum()})")
    # Also on low/mid/high expected subsets
    for lab, sm in [("expected<=0.2", m.expected <= 0.2), ("expected>0.5", m.expected > 0.5)]:
        ok = sm & m.n_cells_gw.notna()
        rs, _ = spearmanr(m.loc[ok, "n_cells_gw"], m.loc[ok, "resid"])
        lines.append(f"  [{lab}] Spearman(resid, n_cells_gw) = {rs:.4f} (n={ok.sum()})")

    # Common-essential check in HCT116 / HEK293T (genes with rho>0.25 in >=3 of 4 Weissman screens)
    w_sets = {}
    for w in ("k562", "rpe1", "hepg2", "jurkat"):
        p = ROOT / "results" / ("k562_phase3" if w == "k562" else f"phase3_{w}") / "per_target.csv"
        dfw = pd.read_csv(p)
        w_sets[w] = set(dfw.loc[dfw["rho"] > 0.25, "target"].astype(str))
    all_w = set().union(*w_sets.values())
    common_ess = {g for g in all_w if sum(g in s for s in w_sets.values()) >= 3}
    lines.append(f"  Common strong-response genes (>=3/4 Weissman lines rho>0.25): n={len(common_ess)}")
    for fn, label in [("classes_hct116_gw.csv", "HCT116 GW*"), ("classes_hek293t_gw.csv", "HEK293T GW*")]:
        dc = pd.read_csv(RES_CEIL / fn)
        ce_m = dc["target"].astype(str).isin(common_ess)
        ke_m = dc["essential"].astype(bool)
        lines.append(f"  {label}: K562-ess det={dc.loc[ke_m, 'response'].mean():.3f} (n={ke_m.sum()}) | "
                     f"common-ess det={dc.loc[ce_m, 'response'].mean():.3f} (n={ce_m.sum()}) | "
                     f"other det={dc.loc[~ce_m, 'response'].mean():.3f} (n={(~ce_m).sum()})")
    txt = "\n".join(lines) + "\n"
    (RES_CEIL / "a4_crossexp_confound.txt").write_text(txt)
    print(txt, flush=True)
    return brows, lines


def part3_scale_invariant_metrics():
    print("\n=== Part 3: Scale-invariant non-Pearson error metrics (nMSE & cosine) ===", flush=True)
    panels = ["k562", "rpe1", "hepg2", "jurkat", "hct116", "hek293t"]
    rows = []
    for ds in panels:
        d = cd.load(ds)
        _, nocell = c3.xline_f(d.xcols)
        gi = d.df.gene_idx.to_numpy()
        rho = d.df.rho.to_numpy()
        tb_all_edges = np.quantile(rho, [1 / 3, 2 / 3])
        rng = np.random.default_rng(20261224)
        agg = {}
        n_reps = 30
        for rep in range(n_reps):
            P, B, T = c3.split(rng, d.df, "random")
            BT = np.r_[B, T]
            n = len(d.df)
            # Fit linear on P, predict BT
            G, W, b = p3.fit_linear(d.D[P], gi[P], d.baseline)
            pr_bt = (G @ W @ G[gi[BT]].T).T + b
            # Also 5-fold CF on P for error models
            e_dict = {k: np.zeros(n) for k in ("mse", "nmse", "cos_err")}
            for ek, fn in [
                ("mse", lambda pr_, ob_, mk_: np.mean(np.where(mk_, (pr_ - ob_) ** 2, 0.0), axis=1) / mk_.mean(1)),
                ("nmse", row_nmse),
                ("cos_err", row_cos_err),
            ]:
                e_dict[ek][BT] = fn(pr_bt, d.D[BT], d.mask[BT])
            for pf in np.array_split(rng.permutation(P), 5):
                tr = np.setdiff1d(P, pf)
                Gp, Wp, bp = p3.fit_linear(d.D[tr], gi[tr], d.baseline)
                pp = (Gp @ Wp @ Gp[gi[pf]].T).T + bp
                e_dict["mse"][pf] = np.mean(np.where(d.mask[pf], (pp - d.D[pf]) ** 2, 0.0), axis=1) / d.mask[pf].mean(1)
                e_dict["nmse"][pf] = row_nmse(pp, d.D[pf], d.mask[pf])
                e_dict["cos_err"][pf] = row_cos_err(pp, d.D[pf], d.mask[pf])
            mf = cd.model_features(d, P, BT, "linear", 200 + rep)
            F = {c: d.df[c].to_numpy(dtype=float) for c in ["rho", "log_cells", "basal", "go_n", *d.xcols]}
            F.update({c: mf[c].to_numpy(dtype=float) for c in mf.columns})
            st = c3.prior_strata(F, d.xcols)
            X = lambda cols: np.column_stack([F[c] for c in cols])  # noqa: E731
            rt_nc = c3.crossfit_on_P(X(nocell), F["rho"], P, BT)
            F["rho_t_nocell"] = rt_nc
            tb = np.digitize(rho[T], tb_all_edges)
            for ek in ("mse", "nmse", "cos_err"):
                e = e_dict[ek]
                s_mod = np.exp(c3.crossfit_on_P(X(c3.MODEL_F), np.log(np.maximum(e, 0) + 1e-8), P, BT))
                s_nc = np.exp(c3.crossfit_on_P(X(["rho_t_nocell"] + c3.MODEL_F + nocell), np.log(np.maximum(e, 0) + 1e-8), P, BT))
                edges_r = np.quantile(rho[P], [1 / 3, 2 / 3])
                bB, bT = np.digitize(rho[B], edges_r), np.digitize(rho[T], edges_r)
                qm = {bb: c3.scp_q((e[B] / s_mod[B])[bB == bb]) for bb in range(3)}
                ups = {
                    "SCP": np.full(len(T), c3.scp_q(e[B])),
                    "NCP-model": s_mod[T] * c3.scp_q(e[B] / s_mod[B]),
                    "NCP-nocell": s_nc[T] * c3.scp_q(e[B] / s_nc[B]),
                    "Mond-prior": s_nc[T] * c3.strat_q(e[B] / s_nc[B], st[B], st[T]),
                    "Oracle-Mond": s_mod[T] * np.array([qm[bb] for bb in bT]),
                }
                for mname, u in ups.items():
                    cov = e[T] <= u
                    key = (ds, ek, mname)
                    agg.setdefault(key, []).append((cov.mean(), cov[tb == 0].mean(), cov[tb == 1].mean(), cov[tb == 2].mean(), np.mean(u < 0.8)))
        for (s_, ek, mname), vals in agg.items():
            a = np.array(vals)
            rows.append(dict(
                screen=s_, error=ek, method=mname,
                marginal=float(np.nanmean(a[:, 0])),
                low=float(np.nanmean(a[:, 1])),
                mid=float(np.nanmean(a[:, 2])),
                high=float(np.nanmean(a[:, 3])),
                info_lt_08=float(np.nanmean(a[:, 4])),
            ))
        print(f"  {ds} done (30 reps x 3 error metrics)", flush=True)
    pd.DataFrame(rows).to_csv(RES_C3 / "a4_scale_invariant_err.csv", index=False)
    return rows


def part4_stratified_selection():
    print("\n=== Part 4: Stratified conformal selection (Mond-select) ===", flush=True)
    rows = []
    # 1. Exact locked split on K562 GW (both all-6+k562ess and no-k562ess)
    for tag, ds in [("k562_gwps_locked_all", "k562_gwps"), ("k562_gwps_locked_no_k562ess", "k562_gwps:rpe1+hepg2+jurkat+hct116_gw+hek293t_gw")]:
        d = cd.load(ds)
        P, B, T = pr.split(len(d.df))
        xr = [c for c in d.xcols if c.startswith("x_rho_")]
        for rule, g in [("has_k562ess", np.isfinite(d.df["x_rho_k562"].to_numpy(float))) if "x_rho_k562" in d.df else ("all_priors", np.isfinite(d.df[xr].to_numpy(float)).all(1)),
                        ("all_priors", np.isfinite(d.df[xr].to_numpy(float)).all(1))]:
            if rule == "has_k562ess" and "no_k562ess" in tag:
                continue
            mf = cd.model_features(d, P, np.r_[B, T], "linear", pr.SEED)
            F = {c: d.df[c].to_numpy(dtype=float) for c in ["rho", "log_cells", "basal", "go_n", *d.xcols]}
            F.update({c: mf[c].to_numpy(dtype=float) for c in mf.columns})
            _, nocell = c3.xline_f(d.xcols)
            r = 1.0 - F["e"]
            thr = float(np.median(r[P]))
            good = r[T] > thr
            null_B = r[B] <= thr
            mu = c3.crossfit_on_P(np.column_stack([F[c] for c in c3.MODEL_F + nocell]), r, P, np.r_[B, T])
            sel_pool = cs.bh(cs.conformal_p(mu[B], null_B, mu[T]), cs.Q)
            sel_mond = np.zeros(len(T), bool)
            for k in (False, True):
                mT, mB = g[T] == k, g[B] == k
                if not mT.any():
                    continue
                p = cs.conformal_p(mu[B][mB], null_B[mB], mu[T][mT]) if mB.sum() >= 20 else cs.conformal_p(mu[B], null_B, mu[T][mT])
                sel_mond[mT] = cs.bh(p, cs.Q)
            for mtag, sel in [("pooled", sel_pool), ("mond_select", sel_mond)]:
                r_dict = dict(
                    setting=tag, rule=rule, method=mtag, rep=0,
                    fdp_all=float((~good[sel]).mean()) if sel.any() else 0.0,
                    power_all=float((sel & good).sum() / max(good.sum(), 1)),
                    n_sel_all=int(sel.sum()),
                    fdp_comp=float((~good[sel & g[T]]).mean()) if (sel & g[T]).any() else np.nan,
                    power_comp=float((sel & g[T] & good).sum() / max((good & g[T]).sum(), 1)),
                    n_sel_comp=int((sel & g[T]).sum()),
                    fdp_incomp=float((~good[sel & ~g[T]]).mean()) if (sel & ~g[T]).any() else np.nan,
                    power_incomp=float((sel & ~g[T] & good).sum() / max((good & ~g[T]).sum(), 1)),
                    n_sel_incomp=int((sel & ~g[T]).sum()),
                )
                rows.append(r_dict)
                print(f"  {tag} [{rule}] {mtag}: all FDP={r_dict['fdp_all']:.3f} pow={r_dict['power_all']:.3f} | "
                      f"comp FDP={r_dict['fdp_comp']:.3f} | incomp FDP={r_dict['fdp_incomp']:.3f}", flush=True)

    # 2. 30 random splits across K562 GW, HCT116 GW, HEK293T GW
    for ds in ("k562_gwps", "hct116_gw", "hek293t_gw"):
        d = cd.load(ds)
        xr = [c for c in d.xcols if c.startswith("x_rho_")]
        g = np.isfinite(d.df[xr].to_numpy(float)).all(1)
        _, nocell = c3.xline_f(d.xcols)
        rng = np.random.default_rng(20261225)
        n = len(d.df)
        nP, nB = int(round(0.40 * n)), int(round(0.25 * n))
        for rep in range(30):
            perm = rng.permutation(n)
            P, B, T = np.sort(perm[:nP]), np.sort(perm[nP:nP + nB]), np.sort(perm[nP + nB:])
            mf = cd.model_features(d, P, np.r_[B, T], "linear", 300 + rep)
            F = {c: d.df[c].to_numpy(dtype=float) for c in ["rho", "log_cells", "basal", "go_n", *d.xcols]}
            F.update({c: mf[c].to_numpy(dtype=float) for c in mf.columns})
            r = 1.0 - F["e"]
            thr = float(np.median(r[P]))
            good = r[T] > thr
            null_B = r[B] <= thr
            mu = c3.crossfit_on_P(np.column_stack([F[c] for c in c3.MODEL_F + nocell]), r, P, np.r_[B, T])
            sel_pool = cs.bh(cs.conformal_p(mu[B], null_B, mu[T]), cs.Q)
            sel_mond = np.zeros(len(T), bool)
            for k in (False, True):
                mT, mB = g[T] == k, g[B] == k
                if not mT.any():
                    continue
                p = cs.conformal_p(mu[B][mB], null_B[mB], mu[T][mT]) if mB.sum() >= 20 else cs.conformal_p(mu[B], null_B, mu[T][mT])
                sel_mond[mT] = cs.bh(p, cs.Q)
            for mtag, sel in [("pooled", sel_pool), ("mond_select", sel_mond)]:
                rows.append(dict(
                    setting=f"{ds}_30splits", rule="all_priors", method=mtag, rep=rep,
                    fdp_all=float((~good[sel]).mean()) if sel.any() else 0.0,
                    power_all=float((sel & good).sum() / max(good.sum(), 1)),
                    n_sel_all=int(sel.sum()),
                    fdp_comp=float((~good[sel & g[T]]).mean()) if (sel & g[T]).any() else np.nan,
                    power_comp=float((sel & g[T] & good).sum() / max((good & g[T]).sum(), 1)),
                    n_sel_comp=int((sel & g[T]).sum()),
                    fdp_incomp=float((~good[sel & ~g[T]]).mean()) if (sel & ~g[T]).any() else np.nan,
                    power_incomp=float((sel & ~g[T] & good).sum() / max((good & ~g[T]).sum(), 1)),
                    n_sel_incomp=int((sel & ~g[T]).sum()),
                ))
        sub = pd.DataFrame([x for x in rows if x["setting"] == f"{ds}_30splits"])
        for mtag in ("pooled", "mond_select"):
            sm = sub[sub.method == mtag]
            print(f"  {ds} 30-split {mtag}: all FDP={sm.fdp_all.mean():.3f} pow={sm.power_all.mean():.3f} | "
                  f"comp FDP={sm.fdp_comp.mean():.3f} pow={sm.power_comp.mean():.3f} | "
                  f"incomp FDP={sm.fdp_incomp.mean():.3f} pow={sm.power_incomp.mean():.3f}", flush=True)
    pd.DataFrame(rows).to_csv(RES_PRO / "a4_stratified_selection.csv", index=False)
    return rows


def main():
    RES_C3.mkdir(parents=True, exist_ok=True)
    RES_CEIL.mkdir(parents=True, exist_ok=True)
    RES_PRO.mkdir(parents=True, exist_ok=True)
    which = set(sys.argv[1].split(",")) if len(sys.argv) > 1 else {"1", "2", "3", "4"}
    if "1" in which:
        part1_centered_vs_ortho()
    if "2" in which:
        part2_crossexp_refined()
    if "3" in which:
        part3_scale_invariant_metrics()
    if "4" in which:
        part4_stratified_selection()
    print("\nA4_DONE", flush=True)


if __name__ == "__main__":
    main()
