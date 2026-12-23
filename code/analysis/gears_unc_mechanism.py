"""
gears_unc_mechanism.py —— GEARS 不确定性为什么与准确度负相关：检验"它跟踪的是逐细胞离散度"

依据：GEARS 的 uncertainty_loss_fct 没有 +logvar 项，logvar 由逐细胞残差 (pred−y)⁴ 驱动（STATUS.md 2026-11-23）。
预测（若机制成立）
  P1  gears_unc 与观测的逐细胞离散度（var / m4，相对对照）强负相关
  P2  条件于离散度后，gears_unc 与准确度 r 的负相关明显减弱（接近 0）
  P3  离散度本身与 r 正相关（效应强的扰动细胞间更分散，也更好预测）
输入：results/gears_k562/per_target.csv（gears_c2.py）、data/gears_k562_local/{cell_stats,obs_bundle}.npz
运行：.venv/bin/python -I -B code/analysis/gears_unc_mechanism.py
"""
import pathlib
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import k562_phase3_minimal as p3  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[2]
DATA = ROOT / "data" / "gears_k562_local"
N_BOOT = 2000


def partial_multi(a, b, Z):
    """秩偏相关：a、b 的秩分别对 Z 各列的秩做线性回归后取残差相关。"""
    ra, rb = p3.rank(a), p3.rank(b)
    M = np.c_[np.ones(len(ra)), np.column_stack([p3.rank(z) for z in Z])]
    ea = ra - M @ np.linalg.lstsq(M, ra, rcond=None)[0]
    eb = rb - M @ np.linalg.lstsq(M, rb, rcond=None)[0]
    return float(np.corrcoef(ea, eb)[0, 1])


def boot_ci(f, n, seed=0):
    rng = np.random.default_rng(seed)
    v = [f(rng.integers(0, n, n)) for _ in range(N_BOOT)]
    return np.percentile(v, [2.5, 97.5])


def main():
    df = pd.read_csv(ROOT / "results" / "gears_k562" / "per_target.csv")
    cs = np.load(DATA / "cell_stats.npz")
    b = np.load(DATA / "obs_bundle.npz", allow_pickle=True)
    assert (cs["conds"].astype(str) == df.cond.to_numpy()).all()
    # 去掉靶基因本身（若在基因集中），与 gears_c2.py 一致
    mask = np.ones(cs["var"].shape, bool)
    ok = df.gene_idx.to_numpy() >= 0
    mask[np.where(ok)[0], df.gene_idx.to_numpy()[ok]] = False
    D = (b["mean"].astype(np.float64) - b["ctrl"]) * mask
    df["obs_norm"] = np.linalg.norm(D, axis=1)
    df["dvar"] = np.where(mask, cs["var"] - cs["ctrl_var"], 0).sum(1) / mask.sum(1)  # 相对对照的平均方差增量
    df["dm4"] = np.where(mask, cs["m4"] - cs["ctrl_m4"], 0).sum(1) / mask.sum(1)

    sub = df[df.gears_unc.notna() & (df.rho > 0.1)].reset_index(drop=True)
    n = len(sub)
    print(f"有 GEARS 预测且 ρ̂ > 0.1 的扰动：{n} 个（折：{sorted(sub.fold.unique())}）\n")
    u, r = sub.gears_unc.to_numpy(), sub.r_gears.to_numpy()
    cols = {k: sub[k].to_numpy() for k in ["dvar", "dm4", "obs_norm", "rho", "n_cells"]}

    def line(lab, f):
        est = f(np.arange(n))
        lo, hi = boot_ci(f, n)
        print(f"  {lab:<44}{est:>7.2f}   [{lo:.2f}, {hi:.2f}]")

    print("P1  gears_unc 与离散度 / 效应大小（Spearman，95% bootstrap CI）")
    for k in ["dvar", "dm4", "obs_norm", "rho", "n_cells"]:
        line(f"ρs(gears_unc, {k})", lambda i, k=k: p3.spearman(u[i], cols[k][i]))
    print("\nP3  离散度与准确度")
    for k in ["dvar", "dm4"]:
        line(f"ρs({k}, r_gears)", lambda i, k=k: p3.spearman(cols[k][i], r[i]))
    print("\nP2  gears_unc 与 r_gears：原始与条件后")
    line("ρs(gears_unc, r)", lambda i: p3.spearman(u[i], r[i]))
    for zs in [["rho"], ["obs_norm"], ["dvar"], ["dm4"], ["dvar", "obs_norm"], ["dm4", "obs_norm", "rho"]]:
        line(f"偏(gears_unc, r | {', '.join(zs)})", lambda i, zs=zs: partial_multi(u[i], r[i], [cols[z][i] for z in zs]))
    print("\n反向：离散度在效应大小之外是否解释 gears_unc")
    for k in ["dvar", "dm4"]:
        line(f"偏(gears_unc, {k} | obs_norm)", lambda i, k=k: partial_multi(u[i], cols[k][i], [cols["obs_norm"][i]]))
    sub[["cond", "fold", "gears_unc", "r_gears", "rho", "obs_norm", "dvar", "dm4"]].to_csv(
        ROOT / "results" / "gears_k562" / "unc_mechanism.csv", index=False)


if __name__ == "__main__":
    main()
