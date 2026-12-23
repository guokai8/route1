"""
gears_metric_ci.py —— GEARS 各置信度在不同准确度指标下的方向，按扰动 bootstrap 给 95% CI（5 折合并）

指标：Pearson r（越大越好）、全基因 MSE、观测效应最大 20 个基因的 MSE（越小越好；表中取负号，统一为"越大越好"）
对每个置信度报告：ρs(C, 指标)、偏 ρs(C, 指标 | 观测效应范数)
输入：data/gears_k562_local（gears_c2.py 同一数据）、results/gears_k562/per_target.csv
运行：.venv/bin/python -I -B code/analysis/gears_metric_ci.py
"""
import pathlib
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import gears_c2 as g  # noqa: E402
import gears_unc_mechanism as m  # noqa: E402
import k562_phase3_minimal as p3  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[2]
N_BOOT = 2000


def main():
    df, D, H0, H1, genes, ctrl, preds = g.load(ROOT / "data" / "gears_k562_local")
    pt = pd.read_csv(ROOT / "results" / "gears_k562" / "per_target.csv").set_index("cond")
    rows = []
    for c, (p, unc) in preds[0].items():
        i = int(np.where(df.cond == c)[0][0])
        keep = np.ones(len(genes), bool)
        if df.gene_idx[i] >= 0:
            keep[df.gene_idx[i]] = False
        d, e = D[i][keep], (p - D[i])[keep]
        top = np.argsort(-np.abs(d))[:20]
        rows.append(dict(cond=c, neg_mse=-np.mean(e ** 2), neg_mse_top20=-np.mean(e[top] ** 2), obs_norm=np.linalg.norm(d)))
    x = pd.DataFrame(rows).set_index("cond").join(pt[["r_gears", "rho", "gears_unc", "nn_gears", "norm_gears"]], how="inner")
    x = x[x.rho > 0.1]
    n = len(x)
    print(f"{n} 个扰动（5 折合并，ρ̂ > 0.1）；括号内为 95% bootstrap CI（{N_BOOT} 次）")
    conf = {"gears_unc": "GEARS 不确定性", "nn_gears": "−NN 距离", "norm_gears": "预测范数"}
    for k, lab in conf.items():
        print(f"\n### 置信度：{lab}")
        print(f"{'指标（越大越好）':<20}{'ρs(C, 指标)':>26}{'偏(C, 指标 | 效应范数)':>30}")
        for met in ["r_gears", "neg_mse", "neg_mse_top20"]:
            c, y, z = x[k].to_numpy(), x[met].to_numpy(), x.obs_norm.to_numpy()
            f1 = lambda i: p3.spearman(c[i], y[i])  # noqa: E731
            f2 = lambda i: m.partial_multi(c[i], y[i], [z[i]])  # noqa: E731
            a, b = m.boot_ci(f1, n), m.boot_ci(f2, n)
            print(f"{met:<20}{f1(np.arange(n)):>10.2f} [{a[0]:.2f}, {a[1]:.2f}]{f2(np.arange(n)):>14.2f} [{b[0]:.2f}, {b[1]:.2f}]")
    print(f"\n指标与效应范数：ρs(r, 范数) = {p3.spearman(x.r_gears, x.obs_norm):.2f}，"
          f"ρs(MSE, 范数) = {p3.spearman(-x.neg_mse, x.obs_norm):.2f}，ρs(top20 MSE, 范数) = {p3.spearman(-x.neg_mse_top20, x.obs_norm):.2f}")


if __name__ == "__main__":
    main()
