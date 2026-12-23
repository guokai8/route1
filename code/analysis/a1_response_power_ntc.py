"""
a1_response_power_ntc.py -- Module A1:
1. Synthetic sparsity power curves on K562 GW, HCT116 GW, HEK293T GW comparing:
   - T_L2 = n * sum(d^2) (original full-gene L2 statistic)
   - T_top50 = n * sum(top 50 d^2)
   - T_top100 = n * sum(top 100 d^2)
   - T_ztop50 = n * sum(top 50 (d / sigma_ntc)^2) (gene-variance-standardized sparse test)
2. Real-target 4-class fractions (knockdown >= 0.3 x detectable response at 1% FPR) under all stats.
3. X-Atlas paired NTC-regression sensitivity: targets AND NTC null both WITHOUT vs both WITH NTC regression (k=1).
Outputs:
  results/ceiling/a1_power_sparse_ntc.json
  results/ceiling/a1_power_sparse_ntc.txt
  results/ceiling/a1_fourclass_paired.csv
"""
import json
import pathlib
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import ceiling_classes as cc  # noqa: E402
import k562_phase3_minimal as p3  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "ceiling"
SEED = 20261223
SPARSITIES = (10, 25, 50, 100, 200, 500)
DELTAS = (0.1, 0.2, 0.3, 0.5, 1.0)
N_SIM = 200


def stats_matrix(D, n_cells, sd_inv):
    """Compute L2, top-50, top-100, and standardized top-50 statistics row-wise."""
    D2 = D * D
    t_l2 = n_cells * D2.sum(1)
    # Fast top-k using np.partition
    k50 = min(50, D.shape[1])
    k100 = min(100, D.shape[1])
    p50 = np.partition(D2, -k50, axis=1)[:, -k50:]
    p100 = np.partition(D2, -k100, axis=1)[:, -k100:]
    t_top50 = n_cells * p50.sum(1)
    t_top100 = n_cells * p100.sum(1)
    Z2 = (D * sd_inv[None, :]) ** 2
    z50 = np.partition(Z2, -k50, axis=1)[:, -k50:]
    t_ztop50 = n_cells * z50.sum(1)
    return {
        "L2": t_l2,
        "top50": t_top50,
        "top100": t_top100,
        "ztop50": t_ztop50,
    }


def ntc_loo_deltas(S, N, ntc_idx):
    """Leave-one-out delta vectors and cell counts for non-targeting guides (>=10 cells)."""
    ctrl_sum = S[ntc_idx].sum((0, 1))
    ctrl_n = N[ntc_idx].sum()
    nk = N[ntc_idx].sum(1).astype(np.float64)
    D_ntc = np.empty((len(ntc_idx), S.shape[2]), dtype=np.float64)
    for i, k in enumerate(ntc_idx):
        s_k = S[k].sum(0)
        n_k = nk[i]
        mu_k = (ctrl_sum - s_k) / (ctrl_n - n_k)
        D_ntc[i] = s_k / n_k - mu_k
    return D_ntc, nk, ctrl_sum, ctrl_n


def ntc_reg_cv_null(S_bm, N, is_ntc, ntc_idx, k=1, n_folds=10):
    """Compute NTC PC1-regressed leave-one-out NTC deltas using 10-fold CV so no NTC enters its own PC1."""
    rng = np.random.default_rng(SEED)
    perm = rng.permutation(len(ntc_idx))
    folds = np.array_split(perm, n_folds)
    D_out = np.empty((len(ntc_idx), S_bm.shape[2]), dtype=np.float64)
    nk = N[ntc_idx].sum(1).astype(np.float64)
    ctrl_sum = S_bm[is_ntc].sum((0, 1))
    ctrl_n = N[is_ntc].sum()
    for f_pos in folds:
        hold = set(ntc_idx[f_pos].tolist())
        train = np.array([idx for idx in ntc_idx if idx not in hold], dtype=int)
        PCs = []
        for h in (0, 1):
            X = S_bm[train, h] / np.maximum(N[train, h, None].astype(np.float64), 1.0)
            X = X - X.mean(0)
            _, _, Vh = np.linalg.svd(X, full_matrices=False)
            if PCs:
                Vh[:k] *= np.sign(np.sum(Vh[:k] * PCs[0], axis=1, keepdims=True))
            PCs.append(Vh[:k])
        P = (PCs[0] + PCs[1]) / 2.0
        P = P / np.linalg.norm(P, axis=1, keepdims=True)
        for pos in f_pos:
            idx = ntc_idx[pos]
            n_k = nk[pos]
            mu_k = (ctrl_sum - S_bm[idx].sum(0)) / (ctrl_n - n_k)
            d = S_bm[idx].sum(0) / n_k - mu_k
            # Project out PC1 axis
            d = d - (d @ P.T) @ P
            D_out[pos] = d
    return D_out, nk


def evaluate_screen(name, path, xatlas, ess):
    print(f"\n=== {name} ===", flush=True)
    z = np.load(path, allow_pickle=True)
    Sraw, N = z["S"].astype(np.float64), z["N"].astype(np.int64)
    tgt, genes = z["guide_target"].astype(str), z["genes"].astype(str)
    is_ntc = tgt == "non-targeting"
    gidx = {g: i for i, g in enumerate(genes)}
    raw_ctrl = Sraw[is_ntc].sum((0, 1)) / N[is_ntc].sum()

    names = sorted({t for t in tgt[~is_ntc] if t in gidx})
    gi = np.array([gidx[t] for t in names])
    St_raw, Nt = cc.target_sums(Sraw, N, tgt, names)
    ok = (Nt > 0).all(1)
    names = [names[i] for i in range(len(names)) if ok[i]]
    gi = gi[ok]
    St_raw, Nt = St_raw[ok], Nt[ok]
    n_t = Nt.sum(1).astype(np.float64)
    pert = St_raw.sum(1)[np.arange(len(gi)), gi] / n_t
    basal = raw_ctrl[gi]
    kd = np.where(basal >= cc.MIN_BASAL, 1.0 - np.expm1(pert) / np.expm1(basal), np.nan)
    is_ess = np.array([t in ess for t in names])

    S_bm = p3.batch_matched(z, Sraw.copy()) if xatlas else Sraw
    ntc_idx = np.where(is_ntc & (N.sum(1) >= 10))[0]

    # Modes: without NTC regression always; with NTC regression (paired!) for X-Atlas
    modes = [("no_ntc_reg", False)]
    if xatlas:
        modes.append(("with_ntc_reg", True))

    power_results = {}
    paired_rows = []
    txt_lines = [f"\n### {name} (n_targets={len(names)}, n_ntc={len(ntc_idx)})"]

    for mode_name, do_reg in modes:
        if do_reg:
            S_use = p3.ntc_regression(z, S_bm.copy(), 1)
            D_ntc, n_ntc = ntc_reg_cv_null(S_bm, N, is_ntc, ntc_idx, k=1, n_folds=10)
        else:
            S_use = S_bm
            D_ntc, n_ntc, _, _ = ntc_loo_deltas(S_bm, N, ntc_idx)

        # Target deltas & reliability (consistent mode!)
        St_u, _ = cc.target_sums(S_use, N, tgt, names)
        cs_u, cn_u = S_use[is_ntc].sum(0), N[is_ntc].sum(0)
        mu_u = S_use[is_ntc].sum((0, 1)) / N[is_ntc].sum()
        D_t = St_u.sum(1) / n_t[:, None] - mu_u
        D_t[np.arange(len(gi)), gi] = 0.0
        rho_u = cc.reliability(St_u, Nt, cs_u, cn_u, gi, np.ones(len(genes), bool))
        ceil_u = np.sqrt(np.clip(rho_u, 0.0, 1.0))

        # Per-gene variance estimate from NTC guides (stabilized floor at 10th pct to avoid div-by-zero)
        ntc_sd = np.sqrt((D_ntc * D_ntc * n_ntc[:, None]).mean(0))
        sd_floor = np.quantile(ntc_sd[ntc_sd > 0], 0.10)
        sd_inv = 1.0 / np.maximum(ntc_sd, sd_floor)

        null_stats = stats_matrix(D_ntc, n_ntc, sd_inv)
        thrs = {k: float(np.quantile(v, cc.NULL_Q)) for k, v in null_stats.items()}
        tgt_stats = stats_matrix(D_t, n_t, sd_inv)
        resp = {k: tgt_stats[k] > thrs[k] for k in thrs}

        # Synthetic power curves (only on primary no_ntc_reg for K562, and both for X-Atlas? Do no_ntc_reg + with_ntc_reg)
        rng = np.random.default_rng(SEED)
        # Match real target cell counts via resampling NTC residuals scaled by sqrt(n_ntc / n_sim)
        sim_grid = {}
        n_genes = D_ntc.shape[1]
        for s in SPARSITIES:
            for dmag in DELTAS:
                pick_ntc = rng.integers(0, len(D_ntc), size=N_SIM)
                pick_n = rng.choice(n_t, size=N_SIM, replace=True)
                scale = np.sqrt(n_ntc[pick_ntc] / pick_n)[:, None]
                D_sim = D_ntc[pick_ntc] * scale
                # Inject sparse signal (random signs, random gene indices)
                for i in range(N_SIM):
                    idx_g = rng.choice(n_genes, size=s, replace=False)
                    signs = rng.choice(np.array([-1.0, 1.0]), size=s)
                    D_sim[i, idx_g] += signs * dmag
                st_sim = stats_matrix(D_sim, pick_n, sd_inv)
                sim_grid[f"s{s}_d{dmag}"] = {k: float(np.mean(st_sim[k] > thrs[k])) for k in thrs}
        power_results[mode_name] = {
            "thresholds": thrs,
            "ceil_le_05": float(np.mean(ceil_u <= 0.5)),
            "ceil_median": float(np.median(ceil_u)),
            "ceil_ess_median": float(np.median(ceil_u[is_ess])),
            "ceil_noness_median": float(np.median(ceil_u[~is_ess])),
            "power_grid": sim_grid,
        }

        # 4-class table across all stats
        txt_lines.append(f"  Mode={mode_name}: ceiling<=0.5={np.mean(ceil_u <= 0.5):.3f}, med={np.median(ceil_u):.3f} "
                         f"(ess={np.median(ceil_u[is_ess]):.3f}, noness={np.median(ceil_u[~is_ess]):.3f})")
        for stat_k in ("L2", "top50", "top100", "ztop50"):
            r_k = resp[stat_k]
            kd_ok = kd >= 0.3
            c_rows = {
                "screen": name, "mode": mode_name, "stat": stat_k, "thr": thrs[stat_k],
                "n_targets": len(names), "frac_detectable": float(r_k.mean()),
                "frac_kd_resp": float((kd_ok & r_k).mean()),
                "frac_kd_noresp": float((kd_ok & ~r_k).mean()),
                "frac_nokd_resp": float((~kd_ok & r_k).mean()),
                "frac_nokd_noresp": float((~kd_ok & ~r_k).mean()),
                "frac_resp_ceil_gt_05": float((ceil_u[r_k] > 0.5).mean()) if r_k.any() else np.nan,
                "frac_noresp_ceil_gt_05": float((ceil_u[~r_k] > 0.5).mean()) if (~r_k).any() else np.nan,
                "frac_ess_resp": float(r_k[is_ess].mean()),
                "frac_noness_resp": float(r_k[~is_ess].mean()),
                "frac_ceil_le_05": float((ceil_u <= 0.5).mean()),
                "ceil_median": float(np.median(ceil_u)),
                "ceil_ess_median": float(np.median(ceil_u[is_ess])),
                "ceil_noness_median": float(np.median(ceil_u[~is_ess])),
            }
            # Required cells multiplier for responding targets with 0 < rho < 0.25
            rho_pos = rho_u[r_k & (rho_u > 0) & (rho_u < 0.25)]
            c_rows["n_resp_undersampled"] = int(len(rho_pos))
            c_rows["mult_median"] = float(np.median((1.0 - rho_pos) / (3.0 * rho_pos))) if len(rho_pos) else np.nan
            paired_rows.append(c_rows)
            txt_lines.append(
                f"    stat={stat_k:<6} det={r_k.mean():.3f} | KD+resp={c_rows['frac_kd_resp']:.3f} "
                f"KD+noresp={c_rows['frac_kd_noresp']:.3f} | ess_det={c_rows['frac_ess_resp']:.3f} "
                f"noness_det={c_rows['frac_noness_resp']:.3f} | resp_ceil>0.5={c_rows['frac_resp_ceil_gt_05']:.3f} "
                f"| mult_med={c_rows['mult_median']:.2f}"
            )

        # Print representative synthetic power slice (delta=0.2, 0.3, 0.5)
        txt_lines.append("    Synthetic power (1% FPR, s genes x delta log1p-CP10K):")
        for dmag in (0.1, 0.2, 0.3, 0.5):
            parts = []
            for s in (10, 25, 50, 200):
                g = sim_grid[f"s{s}_d{dmag}"]
                parts.append(f"s={s}:L2={g['L2']:.2f}/t50={g['top50']:.2f}/z50={g['ztop50']:.2f}")
            txt_lines.append(f"      delta={dmag}: " + " | ".join(parts))

    return power_results, paired_rows, txt_lines


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    ess = set(pd.read_csv(cc.ESS).target.astype(str))
    all_json = {}
    all_rows = []
    all_txt = ["Module A1: Sparse response detection power & X-Atlas paired NTC regression"]
    for name, (path, xatlas) in cc.SCREENS.items():
        if not path.exists():
            print(f"SKIP missing {path}", flush=True)
            continue
        pj, pr, pt = evaluate_screen(name, path, xatlas, ess)
        all_json[name] = pj
        all_rows.extend(pr)
        all_txt.extend(pt)
    (OUT / "a1_power_sparse_ntc.json").write_text(json.dumps(all_json, indent=2))
    pd.DataFrame(all_rows).to_csv(OUT / "a1_fourclass_paired.csv", index=False)
    txt = "\n".join(all_txt) + "\n"
    (OUT / "a1_power_sparse_ntc.txt").write_text(txt)
    print(txt, flush=True)


if __name__ == "__main__":
    main()
