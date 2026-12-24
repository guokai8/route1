"""
state_distributional_eval.py -- Evaluate Arc Institute STATE (ST-SE-Replogle, Cell 2026)
on K562 and RPE1 essential-gene screens for:
  1. Pseudobulk accuracy & reliability ceiling (Pearson r, cosine, nMSE, STATE cell dispersion).
  2. Single-cell distributional metrics (PCA-50 unbiased Energy distance, multi-bandwidth RBF-MMD^2,
     and top-200 HVG mean 1-Wasserstein distance), both raw and signal-normalized (scale-invariant).
  3. Strict exchangeable split-conformal bounds (30 random splits 40% P / 25% B / 35% T)
     using cross-line priors ONLY from the other three Weissman screens (c3_data.XLINE_SOURCES).

Outputs (results/state_eval/):
  state_sc_{k562,rpe1}_per_target.csv
  state_sc_diagnostics.csv
  state_sc_pseudobulk_summary.csv
  state_sc_distributional_summary.csv
  state_sc_selection_summary.csv
  state_sc_summary.txt
"""
import argparse
import pathlib
import sys
import time
import warnings

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr, wasserstein_distance
from sklearn.decomposition import PCA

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
MAX_CELLS = 200
MAX_CTRL = 400


def to_dense(X) -> np.ndarray:
    return np.asarray(X.toarray() if sp.issparse(X) else X, dtype=np.float64)


def energy_unbiased(X: np.ndarray, Y: np.ndarray) -> float:
    nx, ny = len(X), len(Y)
    if nx < 2 or ny < 2:
        return np.nan
    dxy = cdist(X, Y, metric="euclidean").mean()
    dxx = cdist(X, X, metric="euclidean")
    dyy = cdist(Y, Y, metric="euclidean")
    exx = dxx.sum() / (nx * (nx - 1))
    eyy = dyy.sum() / (ny * (ny - 1))
    return float(2.0 * dxy - exx - eyy)


def mmd2_unbiased_multi(X: np.ndarray, Y: np.ndarray, sigmas: np.ndarray) -> float:
    nx, ny = len(X), len(Y)
    if nx < 2 or ny < 2:
        return np.nan
    d2xx = cdist(X, X, metric="sqeuclidean")
    d2yy = cdist(Y, Y, metric="sqeuclidean")
    d2xy = cdist(X, Y, metric="sqeuclidean")
    vals = []
    for sig in sigmas:
        g = 1.0 / max(2.0 * sig * sig, 1e-12)
        kxx = np.exp(-g * d2xx)
        kyy = np.exp(-g * d2yy)
        kxy = np.exp(-g * d2xy)
        np.fill_diagonal(kxx, 0.0)
        np.fill_diagonal(kyy, 0.0)
        m2 = kxx.sum() / (nx * (nx - 1)) + kyy.sum() / (ny * (ny - 1)) - 2.0 * kxy.mean()
        vals.append(m2)
    return float(np.mean(vals))


def mean_w1(X: np.ndarray, Y: np.ndarray) -> float:
    return float(np.mean([wasserstein_distance(X[:, j], Y[:, j]) for j in range(X.shape[1])]))


def rowcorr_excl(A: np.ndarray, B: np.ndarray, excl: np.ndarray) -> np.ndarray:
    out = np.full(len(A), np.nan)
    for i in range(len(A)):
        a, b = A[i], B[i]
        if excl[i] >= 0:
            m = np.ones(len(a), bool)
            m[excl[i]] = False
            a, b = a[m], b[m]
        a = a - a.mean()
        b = b - b.mean()
        den = np.linalg.norm(a) * np.linalg.norm(b)
        if den > 0:
            out[i] = float(np.dot(a, b) / den)
    return out


def eval_cell_line(ds_key: str, n_reps: int = 30):
    t0 = time.time()
    print(f"\n=== STATE (ST-SE) on {ds_key} ===", flush=True)
    ap = ad.read_h5ad(DATA / ds_key / "adata_pred.h5ad")
    ar = ad.read_h5ad(DATA / ds_key / "adata_real.h5ad")
    print(f"  pred: {ap.shape}, obs={list(ap.obs.columns)} | real: {ar.shape}, obs={list(ar.obs.columns)}", flush=True)

    # Identify perturbation column and control label
    pcol = "gene" if "gene" in ar.obs.columns else [c for c in ar.obs.columns if "pert" in c.lower() or "gene" in c.lower()][0]
    pcol_p = "gene" if "gene" in ap.obs.columns else pcol
    p_vals = ap.obs[pcol_p].astype(str).to_numpy()
    r_vals = ar.obs[pcol].astype(str).to_numpy()
    genes = ar.var_names.astype(str).to_numpy()
    if "gene_name" in ar.var.columns:
        gn = ar.var["gene_name"].astype(str).to_numpy()
        if len(set(gn)) > len(set(genes)) * 0.9:
            genes = gn
    g2i = {g: i for i, g in enumerate(genes)}
    assert ap.shape[1] == ar.shape[1], f"Gene dim mismatch: {ap.shape[1]} vs {ar.shape[1]}"

    ctrl_label = "non-targeting"
    if ctrl_label not in set(r_vals):
        cands = [x for x in set(r_vals) if "non" in x.lower() or "ctrl" in x.lower() or "control" in x.lower()]
        ctrl_label = cands[0]
    r_ctrl_idx = np.where(r_vals == ctrl_label)[0]
    p_ctrl_idx = np.where(p_vals == ctrl_label)[0]
    print(f"  pcol={pcol}, ctrl_label={ctrl_label}, real_ctrl={len(r_ctrl_idx)}, pred_ctrl={len(p_ctrl_idx)}", flush=True)

    # Check scale (log1p vs raw counts)
    sample_r = to_dense(ar.X[:min(500, ar.shape[0])])
    sample_p = to_dense(ap.X[:min(500, ap.shape[0])])
    print(f"  scale check: real max={sample_r.max():.2f} mean={sample_r.mean():.3f} | pred max={sample_p.max():.2f} mean={sample_p.mean():.3f}", flush=True)
    need_log = sample_r.max() > 50.0

    def norm_expr(mat: np.ndarray) -> np.ndarray:
        if need_log:
            lib = np.maximum(mat.sum(axis=1, keepdims=True), 1.0)
            return np.log1p(mat / lib * 1e4)
        return mat

    # Common held-out perturbations (>=10 real cells, >=4 pred cells)
    rng = np.random.default_rng(SEED)
    r_groups = {}
    for i, g in enumerate(r_vals):
        if g != ctrl_label:
            r_groups.setdefault(g, []).append(i)
    p_groups = {}
    for i, g in enumerate(p_vals):
        if g != ctrl_label:
            p_groups.setdefault(g, []).append(i)
    perts = sorted(g for g in set(r_groups) & set(p_groups) if len(r_groups[g]) >= 10 and len(p_groups[g]) >= 4)
    print(f"  matched perturbations (>=10 real, >=4 pred): {len(perts)}", flush=True)

    # Real and predicted control matrices
    Xc_r_all = norm_expr(to_dense(ar.X[r_ctrl_idx]))
    perm_c = rng.permutation(len(Xc_r_all))
    mid_c = len(perm_c) // 2
    ctrl0_mean = Xc_r_all[perm_c[:mid_c]].mean(0)
    ctrl1_mean = Xc_r_all[perm_c[mid_c:]].mean(0)
    ctrl_mean = 0.5 * (ctrl0_mean + ctrl1_mean)
    ctrl_sub_idx = rng.choice(len(Xc_r_all), size=min(MAX_CTRL, len(Xc_r_all)), replace=False)
    Xc_r_sub = Xc_r_all[ctrl_sub_idx]

    if len(p_ctrl_idx) >= 10:
        Xc_p_all = norm_expr(to_dense(ap.X[p_ctrl_idx]))
        ctrl_p_mean = Xc_p_all.mean(0)
    else:
        ctrl_p_mean = ctrl_mean

    # Fit PCA-50 and top-200 HVG strictly on real control + sample of real perturbed cells
    samp_r_idx = rng.choice(ar.shape[0], size=min(6000, ar.shape[0]), replace=False)
    X_pca_fit = norm_expr(to_dense(ar.X[samp_r_idx]))
    hvg_var = X_pca_fit.var(axis=0)
    hvg_idx = np.argsort(-hvg_var)[:200]
    pca = PCA(n_components=50, random_state=0).fit(X_pca_fit)
    Xc_r_pca = pca.transform(Xc_r_sub)
    # Median pairwise distance in PCA-50 on control cells for RBF-MMD bandwidths
    med_d = float(np.median(cdist(Xc_r_pca[:min(200, len(Xc_r_pca))], Xc_r_pca[:min(200, len(Xc_r_pca))], metric="euclidean")))
    sigmas = np.array([0.5, 1.0, 2.0]) * max(med_d, 1e-3)
    Xc_r_hvg = Xc_r_sub[:, hvg_idx]
    print(f"  PCA-50 var explained={pca.explained_variance_ratio_.sum():.3f} | med_ctrl_dist={med_d:.3f} ({time.time()-t0:.1f}s)", flush=True)

    # Extract per-perturbation pseudobulk & distributional metrics
    n = len(perts)
    nG = ar.shape[1]
    D = np.zeros((n, nG), dtype=np.float64)
    H0 = np.zeros((n, nG), dtype=np.float64)
    H1 = np.zeros((n, nG), dtype=np.float64)
    P_hat = np.zeros((n, nG), dtype=np.float64)
    excl = np.array([g2i.get(g, -1) for g in perts], dtype=np.int64)
    n_cells = np.zeros(n, dtype=np.int64)
    state_var = np.zeros(n, dtype=np.float64)

    e_energy = np.zeros(n)
    s_energy = np.zeros(n)
    n_energy = np.zeros(n)
    e_mmd = np.zeros(n)
    s_mmd = np.zeros(n)
    n_mmd = np.zeros(n)
    e_w1 = np.zeros(n)
    s_w1 = np.zeros(n)
    n_w1 = np.zeros(n)

    for i, g in enumerate(perts):
        ri = np.array(r_groups[g])
        pi = np.array(p_groups[g])
        n_cells[i] = len(ri)
        Xr = norm_expr(to_dense(ar.X[ri]))
        Xp = norm_expr(to_dense(ap.X[pi]))
        pm = rng.permutation(len(Xr))
        mh = len(pm) // 2
        h0_raw, h1_raw = Xr[pm[:mh]], Xr[pm[mh:]]
        H0[i] = h0_raw.mean(0) - ctrl0_mean
        H1[i] = h1_raw.mean(0) - ctrl1_mean
        D[i] = 0.5 * (H0[i] + H1[i])
        P_hat[i] = Xp.mean(0) - ctrl_p_mean
        state_var[i] = -float(Xp.var(axis=0).mean())  # higher = lower dispersion = more confident

        # Subsample for exact O(M^2) single-cell distributional metrics
        rs = Xr[rng.choice(len(Xr), size=min(MAX_CELLS, len(Xr)), replace=False)]
        ps = Xp[rng.choice(len(Xp), size=min(MAX_CELLS, len(Xp)), replace=False)]
        h0s = h0_raw[rng.choice(len(h0_raw), size=min(MAX_CELLS // 2, len(h0_raw)), replace=False)]
        h1s = h1_raw[rng.choice(len(h1_raw), size=min(MAX_CELLS // 2, len(h1_raw)), replace=False)]

        rs_p, ps_p = pca.transform(rs), pca.transform(ps)
        h0_p, h1_p = pca.transform(h0s), pca.transform(h1s)

        e_energy[i] = max(energy_unbiased(ps_p, rs_p), 0.0)
        s_energy[i] = max(energy_unbiased(rs_p, Xc_r_pca), 0.0)
        n_energy[i] = max(energy_unbiased(h0_p, h1_p), 0.0)

        e_mmd[i] = max(mmd2_unbiased_multi(ps_p, rs_p, sigmas), 0.0)
        s_mmd[i] = max(mmd2_unbiased_multi(rs_p, Xc_r_pca, sigmas), 0.0)
        n_mmd[i] = max(mmd2_unbiased_multi(h0_p, h1_p, sigmas), 0.0)

        e_w1[i] = mean_w1(ps[:, hvg_idx], rs[:, hvg_idx])
        s_w1[i] = mean_w1(rs[:, hvg_idx], Xc_r_hvg)
        n_w1[i] = mean_w1(h0s[:, hvg_idx], h1s[:, hvg_idx])

        if (i + 1) % 250 == 0:
            print(f"  [{ds_key}] processed {i+1}/{n} perturbations ({time.time()-t0:.1f}s)", flush=True)

    # Pseudobulk correlations & errors
    rho = p3.sb(rowcorr_excl(H0, H1, excl))
    r_pb = rowcorr_excl(P_hat, D, excl)
    ceil = np.sqrt(np.maximum(rho, 0.0))
    cos_err = 1.0 - np.array([
        np.dot(P_hat[i], D[i]) / max(np.linalg.norm(P_hat[i]) * np.linalg.norm(D[i]), 1e-12) for i in range(n)
    ])
    nmse = np.array([
        np.sum((P_hat[i] - D[i]) ** 2) / max(np.sum(D[i] ** 2), 1e-12) for i in range(n)
    ])
    norm_state = np.linalg.norm(P_hat, axis=1)
    log_eff = np.log(np.maximum(np.linalg.norm(D, axis=1), 1e-12))

    # Scale-invariant distributional errors & distributional split-half reliability
    sE_floor = max(float(np.quantile(s_energy[s_energy > 0], 0.05)), 1e-4) if (s_energy > 0).any() else 1e-4
    sM_floor = max(float(np.quantile(s_mmd[s_mmd > 0], 0.05)), 1e-6) if (s_mmd > 0).any() else 1e-6
    sW_floor = max(float(np.quantile(s_w1[s_w1 > 0], 0.05)), 1e-4) if (s_w1 > 0).any() else 1e-4
    rho_E = s_energy / (s_energy + 0.5 * n_energy + 1e-12)
    rho_M = s_mmd / (s_mmd + 0.5 * n_mmd + 1e-12)
    nEnergy = e_energy / np.maximum(s_energy, sE_floor)
    nMMD = e_mmd / np.maximum(s_mmd, sM_floor)
    nW1 = e_w1 / np.maximum(s_w1, sW_floor)

    # Cap extreme tail ratios at 99.5% only? NO — keep exact raw values for conformal!
    df = pd.DataFrame(dict(
        target=perts, n_cells=n_cells, gene_idx=excl,
        basal=[ctrl_mean[idx] if idx >= 0 else np.nan for idx in excl],
        log_cells=np.log(n_cells), log_eff=log_eff,
        rho=rho, ceiling=ceil, r_state=r_pb, e_r=1.0 - r_pb,
        cos_err=cos_err, nmse=nmse,
        state_var=state_var, norm_state=norm_state,
        e_energy=e_energy, s_energy=s_energy, n_energy=n_energy, rho_E=rho_E, nEnergy=nEnergy,
        e_mmd=e_mmd, s_mmd=s_mmd, n_mmd=n_mmd, rho_M=rho_M, nMMD=nMMD,
        e_w1=e_w1, s_w1=s_w1, n_w1=n_w1, nW1=nW1,
    ))
    ok = df["rho"].notna() & df["r_state"].notna()
    df = df[ok].reset_index(drop=True)
    D, P_hat = D[ok.to_numpy()], P_hat[ok.to_numpy()]

    # If var_names are anonymous numeric indices (e.g., ST-SE-Replogle 2,000-HVG releases),
    # fill target basal expression from our matching Weissman per_target.csv table.
    pt_csv = cd.PHASE3[ds_key] / "per_target.csv"
    if df["basal"].isna().mean() > 0.5 and pt_csv.exists():
        pt_df = pd.read_csv(pt_csv)[["target", "basal"]].rename(columns={"basal": "_pt_basal"})
        df = df.merge(pt_df, on="target", how="left")
        df["basal"] = df["basal"].fillna(df["_pt_basal"])
        df = df.drop(columns=["_pt_basal"])
        print(f"  filled basal from {pt_csv.name} (non-null={df['basal'].notna().sum()}/{len(df)})", flush=True)

    # Cross-line priors (strictly other 3 Weissman screens)
    go = cd.go_sets(df["target"])
    df["go_n"] = np.log1p([len(g) for g in go])
    xf = cd.xline_features(df["target"].tolist(), cd.XLINE_SOURCES[ds_key])
    df = pd.concat([df, xf], axis=1)
    xcols = list(xf.columns)
    xr_cols = [c for c in xcols if c.startswith("x_rho_")]
    st = np.isfinite(df[xr_cols].to_numpy(float)).all(1)
    J = cd.go_jaccard(go)

    df.to_csv(OUT / f"state_sc_{ds_key}_per_target.csv", index=False)

    # Cross-check reconstructed r_state against official Cell-Eval pearson_delta if present
    sp_official = np.nan
    med_official = np.nan
    off_csv = DATA / f"{ds_key}_results.csv"
    if off_csv.exists():
        off_df = pd.read_csv(off_csv)
        if "perturbation" in off_df.columns and "pearson_delta" in off_df.columns:
            m_off = df[["target", "r_state"]].merge(
                off_df[["perturbation", "pearson_delta"]],
                left_on="target", right_on="perturbation", how="inner",
            ).dropna()
            if len(m_off) >= 10:
                sp_official = float(spearmanr(m_off["r_state"], m_off["pearson_delta"])[0])
                med_official = float(m_off["pearson_delta"].median())
                print(f"  official check (n={len(m_off)}): spearman(r_state, pearson_delta)={sp_official:.3f} | med_r_state={df.r_state.median():.3f} vs med_official={med_official:.3f}")

    # Print diagnostics
    frac_above = float((df["r_state"] > df["ceiling"] + 0.05).mean())
    print(f"  DONE features n={len(df)} n_vars={nG} | rho_med={df.rho.median():.3f} | r_med={df.r_state.median():.3f} | frac>ceil+0.05={frac_above:.3f}")
    print(f"  spearman(r, rho)={spearmanr(df.r_state, df.rho)[0]:.3f} | spearman(state_var, r)={spearmanr(df.state_var, df.r_state)[0]:.3f} | spearman(norm_state, r)={spearmanr(df.norm_state, df.r_state)[0]:.3f}")
    print(f"  dist: spearman(raw_E, rho)={spearmanr(df.e_energy, df.rho)[0]:.3f} | spearman(nEnergy, rho)={spearmanr(df.nEnergy, df.rho)[0]:.3f} | spearman(nMMD, rho)={spearmanr(df.nMMD, df.rho)[0]:.3f} | spearman(nW1, rho)={spearmanr(df.nW1, df.rho)[0]:.3f}")
    print(f"  dist: spearman(rho_E, rho)={spearmanr(df.rho_E, df.rho)[0]:.3f} | spearman(nEnergy, rho_E)={spearmanr(df.nEnergy, df.rho_E)[0]:.3f} | spearman(state_var, -nEnergy)={spearmanr(df.state_var, -df.nEnergy)[0]:.3f}")

    # Conformal calibration across 30 random splits for 4 error metrics:
    # (1) e_r = 1 - r (pseudobulk), (2) nEnergy, (3) nMMD, (4) nW1
    pb_rows, dist_rows, sel_rows = [], [], []
    nn_sp_r_list, nn_sp_nE_list = [], []
    rng_sp = np.random.default_rng(SEED)
    edges_rho = np.quantile(df["rho"], [1 / 3, 2 / 3])
    edges_rE = np.quantile(df["rho_E"], [1 / 3, 2 / 3])
    rawE_thr = float(np.median(df["s_energy"]))
    Dn_all = D / np.maximum(np.linalg.norm(D, axis=1, keepdims=True), 1e-12)
    Pn_all = P_hat / np.maximum(np.linalg.norm(P_hat, axis=1, keepdims=True), 1e-12)
    sim_all = Pn_all @ Dn_all.T

    for rep in range(n_reps):
        perm = rng_sp.permutation(len(df))
        nP, nB = int(round(0.40 * len(df))), int(round(0.25 * len(df)))
        P, B, T = np.sort(perm[:nP]), np.sort(perm[nP:nP + nB]), np.sort(perm[nP + nB:])
        others = np.r_[B, T]
        # Strictly within-P nearest-neighbor cosine similarity
        nn = np.full(len(df), np.nan)
        for idx_arr in (others,):
            nn[idx_arr] = sim_all[np.ix_(idx_arr, P)].max(axis=1)
        sim_PP = sim_all[np.ix_(P, P)].copy()
        np.fill_diagonal(sim_PP, -np.inf)
        nn[P] = sim_PP.max(axis=1)

        F = {c: df[c].to_numpy(float) for c in ["rho", "rho_E", "log_cells", "basal", "go_n", "state_var", "norm_state", *xcols]}
        F["nn_state"] = nn
        nn_sp_r_list.append(float(spearmanr(nn[T], df["r_state"].to_numpy(float)[T])[0]))
        nn_sp_nE_list.append(float(spearmanr(nn[T], -df["nEnergy"].to_numpy(float)[T])[0]))
        q = np.r_[P, others]
        S = J[np.ix_(q, P)].copy()
        S[np.arange(len(P)), np.arange(len(P))] = -np.inf
        F["go_rho"] = np.full(len(df), np.nan)
        F["go_rho"][q] = cd.knn_mean(S, df["rho"].to_numpy(float)[P])
        F["go_eff"] = np.full(len(df), np.nan)
        F["go_eff"][q] = cd.knn_mean(S, df["log_eff"].to_numpy(float)[P])

        X = lambda cols: np.column_stack([F[c] for c in cols])  # noqa: E731
        cf = lambda Xm, y: c3.crossfit_on_P(Xm, y, P, others)  # noqa: E731
        MODEL_F = ["state_var", "nn_state", "norm_state"]
        prior = ["log_cells", "basal", "go_n", "go_rho", "go_eff", *xcols]
        F["rho_t"] = cf(X(prior), F["rho"])

        for err_name, err_vec, rel_edges, rel_vec, info_thr in [
            ("1-r", df["e_r"].to_numpy(float), edges_rho, F["rho"], 0.8),
            ("raw_Energy", df["e_energy"].to_numpy(float), edges_rE, F["rho_E"], rawE_thr),
            ("nEnergy", df["nEnergy"].to_numpy(float), edges_rE, F["rho_E"], 1.0),
            ("nMMD", df["nMMD"].to_numpy(float), edges_rE, F["rho_E"], 1.0),
            ("nW1", df["nW1"].to_numpy(float), edges_rho, F["rho"], 1.0),
        ]:
            s_mod = np.exp(cf(X(MODEL_F), np.log(np.maximum(err_vec, 0.0) + 1e-6)))
            s_xl = np.exp(cf(X(["rho_t", *MODEL_F, *prior]), np.log(np.maximum(err_vec, 0.0) + 1e-6)))
            re_P = np.quantile(rel_vec[P], [1 / 3, 2 / 3])
            bB, bT = np.digitize(rel_vec[B], re_P), np.digitize(rel_vec[T], re_P)
            qm = {bb: c3.scp_q((err_vec[B] / s_mod[B])[bB == bb]) for bb in range(3)}
            ups = {
                "SCP": np.full(len(T), c3.scp_q(err_vec[B])),
                "NCP-model": s_mod[T] * c3.scp_q(err_vec[B] / s_mod[B]),
                "NCP-xline": s_xl[T] * c3.scp_q(err_vec[B] / s_xl[B]),
                "Mond-prior": s_xl[T] * c3.strat_q(err_vec[B] / s_xl[B], st[B], st[T]),
                "Rob2-prior": s_xl[T] * c3.strat_q(err_vec[B] / s_xl[B], st[B], st[T], q=lambda s: c3.robust_q(s, 2)),
                "Oracle-Mond": s_mod[T] * np.array([qm[bb] for bb in bT]),
            }
            rb = np.digitize(rel_vec[T], rel_edges)
            target_list = pb_rows if err_name == "1-r" else dist_rows
            for m, u in ups.items():
                cov = err_vec[T] <= u
                target_list.append(dict(
                    screen=ds_key, metric=err_name, rep=rep, method=m,
                    marg=float(cov.mean()),
                    low=float(cov[rb == 0].mean()) if (rb == 0).any() else np.nan,
                    high=float(cov[rb == 2].mean()) if (rb == 2).any() else np.nan,
                    info=float((u < info_thr).mean()),
                    augrc=float(p3.augrc(-u, err_vec[T])),
                ))

        # Selection on pseudobulk r (r > 0.3 & med_P, q = 0.2)
        r = df["r_state"].to_numpy(float)
        for thr_name, thr in [("r_gt_0.3", 0.3), ("med_P", float(np.median(r[P])))]:
            good = r[T] > thr
            null_B = r[B] <= thr
            for sname, cols in [("model", MODEL_F), ("xline", [*MODEL_F, *prior])]:
                mu = cf(X(cols), r)
                sel_p = cs.bh(cs.conformal_p(mu[B], null_B, mu[T]), cs.Q)
                m_ic, m_co = (~st[T]) & sel_p, st[T] & sel_p
                sel_rows.append(dict(
                    screen=ds_key, thr=thr_name, rep=rep, method=f"{sname}-pool",
                    fdp=float((~good[sel_p]).mean()) if sel_p.any() else 0.0,
                    comp_fdp=float((~good[m_co]).mean()) if m_co.any() else 0.0,
                    incomp_fdp=float((~good[m_ic]).mean()) if m_ic.any() else 0.0,
                    power=float((sel_p & good).sum() / max(good.sum(), 1)),
                ))
                if sname == "xline":
                    sel_m = np.zeros(len(T), bool)
                    for kk in (False, True):
                        mT, mB = st[T] == kk, st[B] == kk
                        if not mT.any():
                            continue
                        p = cs.conformal_p(mu[B][mB], null_B[mB], mu[T][mT]) if mB.sum() >= 20 else cs.conformal_p(mu[B], null_B, mu[T][mT])
                        sel_m[mT] = cs.bh(p, cs.Q)
                    m_ic, m_co = (~st[T]) & sel_m, st[T] & sel_m
                    sel_rows.append(dict(
                        screen=ds_key, thr=thr_name, rep=rep, method="Mond-select",
                        fdp=float((~good[sel_m]).mean()) if sel_m.any() else 0.0,
                        comp_fdp=float((~good[m_co]).mean()) if m_co.any() else 0.0,
                        incomp_fdp=float((~good[m_ic]).mean()) if m_ic.any() else 0.0,
                        power=float((sel_m & good).sum() / max(good.sum(), 1)),
                    ))

    # Build summary stats row
    diag = dict(
        screen=ds_key, n=len(df), n_vars=nG, n_complete=int(st.sum()),
        rho_med=float(df.rho.median()), r_med=float(df.r_state.median()),
        med_official=med_official, sp_official=sp_official,
        frac_gt_ceil_005=frac_above,
        sp_r_rho=float(spearmanr(df.r_state, df.rho)[0]),
        sp_var_r=float(spearmanr(df.state_var, df.r_state)[0]),
        sp_nn_r=float(np.mean(nn_sp_r_list)),
        sp_norm_r=float(spearmanr(df.norm_state, df.r_state)[0]),
        sp_rawE_rho=float(spearmanr(df.e_energy, df.rho)[0]),
        sp_rawE_rhoE=float(spearmanr(df.e_energy, df.rho_E)[0]),
        sp_nE_rho=float(spearmanr(df.nEnergy, df.rho)[0]),
        sp_nE_rhoE=float(spearmanr(df.nEnergy, df.rho_E)[0]),
        sp_nM_rho=float(spearmanr(df.nMMD, df.rho)[0]),
        sp_nW1_rho=float(spearmanr(df.nW1, df.rho)[0]),
        sp_rhoE_rho=float(spearmanr(df.rho_E, df.rho)[0]),
        sp_var_neg_nE=float(spearmanr(df.state_var, -df.nEnergy)[0]),
        sp_nn_neg_nE=float(np.mean(nn_sp_nE_list)),
        elapsed_s=round(time.time() - t0, 1),
    )
    return diag, pd.DataFrame(pb_rows), pd.DataFrame(dist_rows), pd.DataFrame(sel_rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--screens", nargs="+", default=["k562", "rpe1"])
    parser.add_argument("--n-reps", type=int, default=30)
    args = parser.parse_args()

    OUT.mkdir(parents=True, exist_ok=True)
    diags, pbs, dists, sels = [], [], [], []
    for ds in args.screens:
        dg, pb, dt, sl = eval_cell_line(ds, n_reps=args.n_reps)
        diags.append(dg)
        pbs.append(pb)
        dists.append(dt)
        sels.append(sl)
    df_dg = pd.DataFrame(diags)
    df_pb = pd.concat(pbs).groupby(["screen", "metric", "method"], sort=False).mean(numeric_only=True).drop(columns=["rep"]).reset_index()
    df_dt = pd.concat(dists).groupby(["screen", "metric", "method"], sort=False).mean(numeric_only=True).drop(columns=["rep"]).reset_index()
    df_sl = pd.concat(sels).groupby(["screen", "thr", "method"], sort=False).mean(numeric_only=True).drop(columns=["rep"]).reset_index()
    df_dg.to_csv(OUT / "state_sc_diagnostics.csv", index=False)
    df_pb.to_csv(OUT / "state_sc_pseudobulk_summary.csv", index=False)
    df_dt.to_csv(OUT / "state_sc_distributional_summary.csv", index=False)
    df_sl.to_csv(OUT / "state_sc_selection_summary.csv", index=False)
    txt = (
        "=== Arc Institute STATE (ST-SE-Replogle, Cell 2026) Single-Cell .h5ad Evaluation ===\n\n"
        "--- Diagnostics ---\n" + df_dg.round(3).to_string(index=False) + "\n\n"
        "--- Pseudobulk Bounds (1 - r, 30 splits) ---\n" + df_pb.round(3).to_string(index=False) + "\n\n"
        "--- Pseudobulk Selection (q = 0.20, 30 splits) ---\n" + df_sl.round(3).to_string(index=False) + "\n\n"
        "--- Single-Cell Distributional Bounds (raw_Energy, nEnergy, nMMD, nW1; 30 splits) ---\n" + df_dt.round(3).to_string(index=False) + "\n"
    )
    (OUT / "state_sc_summary.txt").write_text(txt)
    print("\n" + txt)


if __name__ == "__main__":
    main()
