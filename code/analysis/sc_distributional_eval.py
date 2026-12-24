"""
sc_distributional_eval.py -- Single-cell distributional error metrics (PCA-50 unbiased
Energy distance, multi-bandwidth RBF-MMD^2, and top-200 HVG mean 1-Wasserstein W1)
on K562 and RPE1 essential-gene Perturb-seq screens using exact 5-fold GEARS held-out
predictions shifted onto real control single-cell clouds (P_hat_i = X_ctrl + delta_hat_i).

Computes both raw and signal-normalized (scale-invariant) distributional errors,
distributional split-half reliability rho_E, and strict within-fold exchangeable
split-conformal bounds (20 reps x 5 folds = 100 splits) using cross-line priors.

Run:
  .venv/bin/python -I -B code/analysis/sc_distributional_eval.py k562
  .venv/bin/python -I -B code/analysis/sc_distributional_eval.py rpe1
  .venv/bin/python -I -B code/analysis/sc_distributional_eval.py summarize
"""
import json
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
import k562_phase3_minimal as p3  # noqa: E402

warnings.filterwarnings("ignore")
ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "sc_distributional"
MAX_CELLS = 150
MAX_CTRL = 300
SEED = 20261224

CFG = {
    "k562": dict(
        h5ad=ROOT / "data" / "gears_local" / "replogle_k562_essential" / "perturb_processed.h5ad",
        pred_dir=ROOT / "data" / "gears_k562_local",
        res_csv=ROOT / "results" / "gears_k562" / "per_target.csv",
    ),
    "rpe1": dict(
        h5ad=ROOT / "data" / "gears_rpe1" / "raw" / "replogle_rpe1_essential" / "perturb_processed.h5ad",
        pred_dir=ROOT / "data" / "gears_rpe1_local",
        res_csv=ROOT / "results" / "gears_rpe1" / "per_target.csv",
    ),
}


def to_dense(X) -> np.ndarray:
    return np.asarray(X.toarray() if sp.issparse(X) else X, dtype=np.float64)


def energy_unbiased(X: np.ndarray, Y: np.ndarray) -> float:
    nx, ny = len(X), len(Y)
    if nx < 2 or ny < 2:
        return np.nan
    dxy = cdist(X, Y, metric="euclidean").mean()
    dxx = cdist(X, X, metric="euclidean")
    dyy = cdist(Y, Y, metric="euclidean")
    return float(2.0 * dxy - dxx.sum() / (nx * (nx - 1)) - dyy.sum() / (ny * (ny - 1)))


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
        vals.append(kxx.sum() / (nx * (nx - 1)) + kyy.sum() / (ny * (ny - 1)) - 2.0 * kxy.mean())
    return float(np.mean(vals))


def mean_w1(X: np.ndarray, Y: np.ndarray) -> float:
    return float(np.mean([wasserstein_distance(X[:, j], Y[:, j]) for j in range(X.shape[1])]))


def extract_features(ds: str):
    """Compute per-perturbation single-cell distributional errors (works standalone on studio too)."""
    OUT.mkdir(parents=True, exist_ok=True)
    cfg = CFG[ds]
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    print(f"=== Single-cell distributional metrics: {ds} ===", flush=True)
    a = ad.read_h5ad(cfg["h5ad"])
    conds_all = a.obs["condition"].astype(str).to_numpy()
    ctrl_idx = np.where(conds_all == "ctrl")[0]
    b = np.load(cfg["pred_dir"] / "obs_bundle.npz", allow_pickle=True)
    ctrl_mean = b["ctrl"].astype(np.float64)
    folds = json.loads((cfg["pred_dir"] / "folds.json").read_text())
    fold_of = {c: int(f) for f, v in folds.items() for c in v["test"]}
    preds = {}
    for fp in sorted(cfg["pred_dir"].glob("fold*_seed0.npz")):
        z = np.load(fp, allow_pickle=True)
        for c, p, u in zip(z["conds"].astype(str), z["pred"], z["unc"]):
            preds[c] = p.astype(np.float64) - ctrl_mean

    # Subsample control cloud (real)
    Xc_sub = to_dense(a.X[rng.choice(ctrl_idx, size=min(MAX_CTRL, len(ctrl_idx)), replace=False)])
    samp_idx = rng.choice(a.shape[0], size=min(5000, a.shape[0]), replace=False)
    Xsamp = to_dense(a.X[samp_idx])
    hvg_idx = np.argsort(-Xsamp.var(axis=0))[:200]
    pca = PCA(n_components=50, random_state=0).fit(Xsamp)
    Xc_pca = pca.transform(Xc_sub)
    med_d = float(np.median(cdist(Xc_pca[:200], Xc_pca[:200], metric="euclidean")))
    sigmas = np.array([0.5, 1.0, 2.0]) * max(med_d, 1e-3)
    Xc_hvg = Xc_sub[:, hvg_idx]
    # Precompute PCA projection of shifted control cloud: PCA(X_ctrl + d) = PCA(X_ctrl) + d @ V^T
    V = pca.components_  # (50, G)
    print(f"  h5ad={a.shape}, preds={len(preds)}, PCA-50 var={pca.explained_variance_ratio_.sum():.3f}, med_d={med_d:.2f} ({time.time()-t0:.1f}s)", flush=True)

    # Group real cell indices by condition
    groups = {}
    for i, c in enumerate(conds_all):
        if c in preds:
            groups.setdefault(c, []).append(i)

    rows = []
    for k, c in enumerate(sorted(groups)):
        ri = np.array(groups[c])
        if len(ri) < 10:
            continue
        Xr = to_dense(a.X[rng.choice(ri, size=min(MAX_CELLS, len(ri)), replace=False)])
        pm = rng.permutation(len(Xr))
        mh = len(pm) // 2
        h0, h1 = Xr[pm[:mh]], Xr[pm[mh:]]
        d_hat = preds[c]

        Xr_p = pca.transform(Xr)
        h0_p, h1_p = pca.transform(h0), pca.transform(h1)
        Xp_p = Xc_pca + (d_hat @ V.T)[None, :]  # exact PCA of X_ctrl + d_hat

        eE = max(energy_unbiased(Xp_p, Xr_p), 0.0)
        sE = max(energy_unbiased(Xr_p, Xc_pca), 0.0)
        nE = max(energy_unbiased(h0_p, h1_p), 0.0)
        eM = max(mmd2_unbiased_multi(Xp_p, Xr_p, sigmas), 0.0)
        sM = max(mmd2_unbiased_multi(Xr_p, Xc_pca, sigmas), 0.0)
        nM = max(mmd2_unbiased_multi(h0_p, h1_p, sigmas), 0.0)
        Xp_hvg = Xc_hvg + d_hat[hvg_idx][None, :]
        eW = mean_w1(Xp_hvg, Xr[:, hvg_idx])
        sW = mean_w1(Xr[:, hvg_idx], Xc_hvg)
        nW = mean_w1(h0[:, hvg_idx], h1[:, hvg_idx])

        rows.append(dict(
            cond=c, fold=fold_of.get(c, -1), n_real=len(ri),
            e_energy=eE, s_energy=sE, n_energy=nE,
            e_mmd=eM, s_mmd=sM, n_mmd=nM,
            e_w1=eW, s_w1=sW, n_w1=nW,
        ))
        if (k + 1) % 300 == 0:
            print(f"  [{ds}] {k+1}/{len(groups)} ({time.time()-t0:.1f}s)", flush=True)

    df = pd.DataFrame(rows)
    sE_floor = max(float(np.quantile(df.s_energy[df.s_energy > 0], 0.05)), 1e-4)
    sM_floor = max(float(np.quantile(df.s_mmd[df.s_mmd > 0], 0.05)), 1e-6)
    sW_floor = max(float(np.quantile(df.s_w1[df.s_w1 > 0], 0.05)), 1e-4)
    df["rho_E"] = df.s_energy / (df.s_energy + 0.5 * df.n_energy + 1e-12)
    df["rho_M"] = df.s_mmd / (df.s_mmd + 0.5 * df.n_mmd + 1e-12)
    df["nEnergy"] = df.e_energy / np.maximum(df.s_energy, sE_floor)
    df["nMMD"] = df.e_mmd / np.maximum(df.s_mmd, sM_floor)
    df["nW1"] = df.e_w1 / np.maximum(df.s_w1, sW_floor)
    out_csv = OUT / f"sc_dist_{ds}_raw.csv"
    df.to_csv(out_csv, index=False)
    print(f"  SAVED {out_csv} (n={len(df)}, elapsed={time.time()-t0:.1f}s)", flush=True)


def summarize():
    """Join raw distributional CSVs with per_target.csv + cross-line priors and run conformal bounds."""
    OUT.mkdir(parents=True, exist_ok=True)
    all_diag, all_b = [], []
    rng = np.random.default_rng(SEED)
    MODEL_F = ["gears_unc", "nn_gears", "norm_gears"]

    for ds in ("k562", "rpe1"):
        raw_p = OUT / f"sc_dist_{ds}_raw.csv"
        if not raw_p.exists():
            print(f"SKIP missing {raw_p}")
            continue
        raw = pd.read_csv(raw_p)
        pt = pd.read_csv(CFG[ds]["res_csv"])
        df = pt.merge(raw.drop(columns=["fold"]), on="cond", how="inner")
        df = df[df.rho.notna() & df.r_gears.notna()].reset_index(drop=True)
        df["log_cells"] = np.log(df.n_cells)
        go = cd.go_sets(df.pert_gene)
        df["go_n"] = np.log1p([len(g) for g in go])
        b = np.load(CFG[ds]["pred_dir"] / "obs_bundle.npz", allow_pickle=True)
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
        xf = cd.xline_features(df.pert_gene.tolist(), cd.XLINE_SOURCES[ds])
        df = pd.concat([df, xf], axis=1)
        xcols = list(xf.columns)
        xr = [c for c in xcols if c.startswith("x_rho_")]
        st = np.isfinite(df[xr].to_numpy(float)).all(1)
        J = cd.go_jaccard(go)
        df.to_csv(OUT / f"sc_dist_{ds}_per_target.csv", index=False)

        all_diag.append(dict(
            screen=ds.upper(), n=len(df),
            sp_rhoE_rho=float(spearmanr(df.rho_E, df.rho)[0]),
            sp_eE_rho=float(spearmanr(df.e_energy, df.rho)[0]),
            sp_nE_rho=float(spearmanr(df.nEnergy, df.rho)[0]),
            sp_nE_rhoE=float(spearmanr(df.nEnergy, df.rho_E)[0]),
            sp_nM_rho=float(spearmanr(df.nMMD, df.rho)[0]),
            sp_nW1_rho=float(spearmanr(df.nW1, df.rho)[0]),
            sp_unc_neg_nE=float(spearmanr(df.gears_unc, -df.nEnergy)[0]),
        ))

        # Within-fold exchangeable conformal bounds (20 reps x 5 folds = 100 splits)
        edges_rho = np.quantile(df["rho"], [1 / 3, 2 / 3])
        for f in sorted(df.fold.unique()):
            for _ in range(20):
                P = np.where(df.fold != f)[0]
                te = np.where(df.fold == f)[0]
                pm = rng.permutation(te)
                B, T = pm[: len(te) // 2], pm[len(te) // 2:]
                others = np.r_[B, T]
                F = {c: df[c].to_numpy(float) for c in ["rho", "log_cells", "basal", "go_n", *MODEL_F, *xcols]}
                q = np.r_[P, others]
                S = J[np.ix_(q, P)].copy()
                S[np.arange(len(P)), np.arange(len(P))] = -np.inf
                F["go_rho"] = np.full(len(df), np.nan)
                F["go_rho"][q] = cd.knn_mean(S, df.rho.to_numpy(float)[P])
                F["go_eff"] = np.full(len(df), np.nan)
                F["go_eff"][q] = cd.knn_mean(S, df.log_eff.to_numpy(float)[P])
                X = lambda cols: np.column_stack([F[c] for c in cols])  # noqa: E731
                cf = lambda Xm, y: c3.crossfit_on_P(Xm, y, P, others)  # noqa: E731
                prior = ["log_cells", "basal", "go_n", "go_rho", "go_eff", *xcols]
                F["rho_t"] = cf(X(prior), F["rho"])
                re_P = np.quantile(F["rho"][P], [1 / 3, 2 / 3])
                bB, bT = np.digitize(F["rho"][B], re_P), np.digitize(F["rho"][T], re_P)
                rb = np.digitize(F["rho"][T], edges_rho)

                for mname, e_vec in [
                    ("raw_Energy", df.e_energy.to_numpy(float)),
                    ("nEnergy", df.nEnergy.to_numpy(float)),
                    ("nMMD", df.nMMD.to_numpy(float)),
                    ("nW1", df.nW1.to_numpy(float)),
                ]:
                    s_mod = np.exp(cf(X(MODEL_F), np.log(np.maximum(e_vec, 0.0) + 1e-6)))
                    s_xl = np.exp(cf(X(["rho_t", *MODEL_F, *prior]), np.log(np.maximum(e_vec, 0.0) + 1e-6)))
                    qm = {bb: c3.scp_q((e_vec[B] / s_mod[B])[bB == bb]) for bb in range(3)}
                    ups = {
                        "SCP": np.full(len(T), c3.scp_q(e_vec[B])),
                        "NCP-model": s_mod[T] * c3.scp_q(e_vec[B] / s_mod[B]),
                        "Mond-prior": s_xl[T] * c3.strat_q(e_vec[B] / s_xl[B], st[B], st[T]),
                        "Rob2-prior": s_xl[T] * c3.strat_q(e_vec[B] / s_xl[B], st[B], st[T], q=lambda s: c3.robust_q(s, 2)),
                        "Oracle-Mond": s_mod[T] * np.array([qm[bb] for bb in bT]),
                    }
                    for meth, u in ups.items():
                        cov = e_vec[T] <= u
                        all_b.append(dict(
                            screen=ds.upper(), metric=mname, method=meth,
                            marg=float(cov.mean()),
                            low=float(cov[rb == 0].mean()) if (rb == 0).any() else np.nan,
                            high=float(cov[rb == 2].mean()) if (rb == 2).any() else np.nan,
                            augrc=float(p3.augrc(-u, e_vec[T])),
                        ))

    df_dg = pd.DataFrame(all_diag)
    df_b = pd.DataFrame(all_b).groupby(["screen", "metric", "method"], sort=False).mean(numeric_only=True).reset_index()
    df_dg.to_csv(OUT / "sc_dist_diagnostics.csv", index=False)
    df_b.to_csv(OUT / "sc_dist_summary.csv", index=False)
    txt = (
        "=== Single-Cell Distributional Metrics (GEARS 5-fold, PCA-50 unbiased Energy & RBF-MMD^2, top-200 HVG 1-Wasserstein) ===\n\n"
        "--- Correlations with Reliability ---\n" + df_dg.round(3).to_string(index=False) + "\n\n"
        "--- Exchangeable Within-Fold Conformal Bounds (100 splits, target 0.90) ---\n" + df_b.round(3).to_string(index=False) + "\n"
    )
    (OUT / "sc_dist_summary.txt").write_text(txt)
    print(txt)


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "k562"
    if mode in ("k562", "rpe1"):
        extract_features(mode)
    elif mode == "summarize":
        summarize()
