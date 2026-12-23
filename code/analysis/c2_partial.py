"""
c2_partial.py —— 审稿意见 R2-M1、R3-m5：准确度与信度的关联是否只是效应大小；√ρ̂ 衰减天花板。

对 6 个 CRISPRi 筛选（results/<phase3>/per_target.csv；均值基线与线性模型的 5 折交叉拟合 r）：
  1. Spearman 偏相关（秩残差法）：r 与 ρ̂ | log 效应、log 细胞数；r 与 log 效应 | ρ̂、log 细胞数
  2. 衰减天花板：经典测量误差下，预测与带噪观测的相关上限为 √ρ̂（而非 ρ̂）；报告 r > √ρ̂ 的比例
     与"天花板效率"η = r / √ρ̂ 的中位数（ρ̂ > 0.1）
  3. 信度的跨细胞系迁移是否只是效应大小的迁移：本筛选 ρ̂ 与其他三个筛选同基因 ρ̂ 均值的 Spearman 偏相关，
     控制本筛选与他筛选的 log 效应
输出：results/c2_revision/partial.txt
运行：.venv/bin/python -I -B code/analysis/c2_partial.py
"""
import pathlib
import sys

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import c3_data as cd  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "c2_revision"
SCREENS = ["k562", "rpe1", "hepg2", "jurkat", "hct116", "hek293t"]


def partial_spearman(x, y, Z):
    """秩变换后，对控制变量做线性回归取残差，再求相关。"""
    rx, ry = rankdata(x), rankdata(y)
    Zr = np.column_stack([np.ones(len(x))] + [rankdata(z) for z in Z.T])
    res = lambda v: v - Zr @ np.linalg.lstsq(Zr, v, rcond=None)[0]  # noqa: E731
    return float(np.corrcoef(res(rx), res(ry))[0, 1])


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    lines = ["筛选 | 模型 | ρs(r, ρ̂) | 偏 ρs(r, ρ̂ | 效应, 细胞) | ρs(r, log 效应) | 偏 ρs(r, 效应 | ρ̂, 细胞) | r > √ρ̂ 比例 | η 中位（ρ̂ > 0.1）"]
    xl = []
    for ds in SCREENS:
        d = cd.load(ds)
        pt = pd.read_csv(cd.PHASE3[ds] / "per_target.csv").set_index("target")
        df = d.df.set_index("target").join(pt[["r_mean", "r_linear"]], how="inner")
        df = df[np.isfinite(df.r_mean) & np.isfinite(df.r_linear) & np.isfinite(df.rho)]
        for m in ("r_mean", "r_linear"):
            r, rho, eff, cells = df[m].to_numpy(), df.rho.to_numpy(), df.log_eff.to_numpy(), df.log_cells.to_numpy()
            ok = rho > 0.1
            eta = r[ok] / np.sqrt(rho[ok])
            lines.append(f"{ds:<8}| {m:<9}| {spearmanr(r, rho)[0]:.2f} | {partial_spearman(r, rho, np.c_[eff, cells]):.2f} | "
                         f"{spearmanr(r, eff)[0]:.2f} | {partial_spearman(r, eff, np.c_[rho, cells]):.2f} | "
                         f"{np.mean(r[ok] > np.sqrt(rho[ok])):.3f} | {np.median(eta):.2f}")
        # 跨细胞系迁移：他筛选同基因 ρ̂ 均值
        xr = df[[c for c in df.columns if c.startswith("x_rho_")]].mean(1)
        xe = df[[c for c in df.columns if c.startswith("x_eff_")]].mean(1)
        ok = xr.notna() & xe.notna()
        a = df[ok]
        xl.append(f"{ds:<8}| n = {ok.sum():>4} | ρs(ρ̂, 他筛选 ρ̂) {spearmanr(a.rho, xr[ok])[0]:.2f} | "
                  f"偏（控制本筛选与他筛选 log 效应）{partial_spearman(a.rho.to_numpy(), xr[ok].to_numpy(), np.c_[a.log_eff, xe[ok]]):.2f} | "
                  f"ρs(ρ̂, 本筛选 log 效应) {spearmanr(a.rho, a.log_eff)[0]:.2f}")
    txt = "\n".join(lines + ["", "信度的跨细胞系迁移是否只是效应大小："] + xl)
    print(txt)
    (OUT / "partial.txt").write_text(txt + "\n")


if __name__ == "__main__":
    main()
