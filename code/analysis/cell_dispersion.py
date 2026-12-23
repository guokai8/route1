"""
cell_dispersion.py —— 每个扰动条件的逐细胞离散度（GEARS 官方 K562 essential 数据，全部细胞）

目的：检验"GEARS 的不确定性头主要在学逐细胞残差大小"。
依据：GEARS 的 uncertainty_loss_fct（utils.py 第 338 行）= Σ[(pred−y)⁴ + reg·exp(−logvar)·(pred−y)⁴]，
没有 +logvar 项，logvar 由逐细胞残差（含细胞间离散度）驱动。
输出（每个条件，在 GEARS 的 5000 个基因上）
  var     逐基因的细胞间方差，(条件数, 基因数) float32
  m4      逐基因的四阶中心矩（GEARS 损失用四次方），(条件数, 基因数) float32
  ctrl_var / ctrl_m4  对照细胞的同样统计
运行：.venv-gears/bin/python -B code/analysis/cell_dispersion.py
      → data/gears_k562_local/cell_stats.npz
"""
import pathlib

import anndata as ad
import numpy as np
import scipy.sparse as sp

ROOT = pathlib.Path(__file__).resolve().parents[2]
H5AD = ROOT / "data" / "gears_local" / "replogle_k562_essential" / "perturb_processed.h5ad"
OUT = ROOT / "data" / "gears_k562_local" / "cell_stats.npz"


def central_moments(A: sp.csr_matrix, X: sp.csr_matrix) -> tuple[np.ndarray, np.ndarray]:
    """A：组 × 细胞的 0/1 指示矩阵。返回每组逐基因的方差与四阶中心矩（由原点矩换算）。"""
    n = np.asarray(A.sum(1)).ravel()[:, None]
    e = [np.asarray((A @ X.power(k)).todense()) / n for k in (1, 2, 3, 4)]
    mu = e[0]
    var = e[1] - mu**2
    m4 = e[3] - 4 * mu * e[2] + 6 * mu**2 * e[1] - 3 * mu**4
    return np.maximum(var, 0), np.maximum(m4, 0)


def main():
    a = ad.read_h5ad(H5AD)
    X = a.X.tocsr().astype(np.float64) if sp.issparse(a.X) else sp.csr_matrix(a.X, dtype=np.float64)
    cond = np.asarray(a.obs["condition"].astype(str))
    b = np.load(OUT.parent / "obs_bundle.npz", allow_pickle=True)
    conds = b["conds"].astype(str)
    assert (np.asarray(a.var["gene_name"].astype(str)) == b["genes"].astype(str)).all(), "基因顺序与 obs_bundle 不一致"
    ci = {c: i for i, c in enumerate(conds)}
    rows = np.array([ci.get(c, -1) for c in cond])
    keep = rows >= 0
    A = sp.csr_matrix((np.ones(keep.sum()), (rows[keep], np.where(keep)[0])), shape=(len(conds), X.shape[0]))
    var, m4 = central_moments(A, X)
    isc = cond == "ctrl"
    Ac = sp.csr_matrix((np.ones(isc.sum()), (np.zeros(isc.sum(), int), np.where(isc)[0])), shape=(1, X.shape[0]))
    cvar, cm4 = central_moments(Ac, X)
    n = np.asarray(A.sum(1)).ravel()
    assert (n == b["n_cells"]).all(), "细胞数与 obs_bundle 不一致"
    # 自检：一阶矩应与 obs_bundle 的条件均值一致
    mu = np.asarray((A @ X).todense()) / n[:, None]
    err = np.abs(mu - b["mean"]).max()
    assert err < 1e-4, f"均值与 obs_bundle 不一致：{err}"
    np.savez(OUT, conds=conds, var=var.astype(np.float32), m4=m4.astype(np.float32),
             ctrl_var=cvar[0].astype(np.float32), ctrl_m4=cm4[0].astype(np.float32), n_cells=n)
    print(f"{len(conds)} 个条件 × {X.shape[1]} 个基因；均值自检最大误差 {err:.2e}")
    print(f"逐条件平均方差：中位 {np.median(var.mean(1)):.4f}（对照 {cvar.mean():.4f}）")
    print("→", OUT)


if __name__ == "__main__":
    main()
