"""
ceiling_atlas.py —— "虚拟细胞能预测多少"：全基因组筛选中，测量信度给每个扰动的准确度设了多高的上限。

逻辑：观测 delta = 真实响应 + 测量噪声。完美模型（预测 = 真实响应）与观测的相关期望约为 √ρ̂（ρ̂ = 全部细胞的
Spearman–Brown 信度）。所以 √ρ̂ 是任何模型在该扰动上能达到的 r 的上限（数据测得多准，最多能验证多准）。
直接检验：用一半细胞作为"完美预测"（真实响应的无偏噪声估计）去预测另一半，r(H0, H1) 是半深度下的经验上限，
  它的 SB 外推就是 ρ̂；线性模型 r 与 √ρ̂ 的比值 = 模型已用掉的上限比例（η）。
报告（每个筛选）：
  1. 上限分布：√ρ̂ 的中位；√ρ̂ > 0.5 / 0.7 的扰动比例（即使完美模型，r > 0.5 / 0.7 也只可能出现在这些扰动上）
  2. 模型离上限多远：线性模型与均值基线的 r 中位；η = r / √ρ̂ 中位（ρ̂ > 0.1）；r > 0.5 的扰动比例 vs 上限允许的比例
  3. 中心化（扰动特异部分）：同上，用 ρ̂_c 与 r_c（线性模型）
  4. 全基因组筛选：按"必需 / 非必需"（是否在 K562 essential 文库中）分开
数据：results/*/per_target.csv（k562_phase3_minimal.py 的输出）
运行：.venv/bin/python -I -B code/analysis/ceiling_atlas.py
输出：results/ceiling/atlas.txt 与 atlas.csv
"""
import pathlib

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "ceiling"
SCREENS = {"K562 essential": "k562_phase3", "RPE1 essential": "phase3_rpe1", "HepG2 essential": "phase3_hepg2",
           "Jurkat essential": "phase3_jurkat", "HCT116 (X-Atlas, panel)": "phase3_xatlas_hct116",
           "HEK293T (X-Atlas, panel)": "phase3_xatlas_hek293t", "K562 genome-wide": "phase3_k562_gwps",
           "HCT116 genome-wide (X-Atlas)": "phase3_xatlas_hct116_gw", "HEK293T genome-wide (X-Atlas)": "phase3_xatlas_hek293t_gw"}


def summarize(t: pd.DataFrame, rho: str, r: str, r_mean: str | None) -> dict:
    ceil = np.sqrt(np.clip(t[rho].to_numpy(float), 0, 1))
    rl = t[r].to_numpy(float)
    ok = t[rho].to_numpy(float) > 0.1
    out = dict(n=len(t), ceil_med=np.median(ceil), ceil_gt05=np.mean(ceil > 0.5), ceil_gt07=np.mean(ceil > 0.7),
               r_med=np.median(rl), r_gt05=np.mean(rl > 0.5), eta_med=np.median(rl[ok] / ceil[ok]),
               frac_rel=np.mean(ok), above_ceil=np.mean(rl > ceil + 0.05))
    if r_mean:
        out["r_mean_med"] = np.median(t[r_mean].to_numpy(float))
    return out


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    ess = set(pd.read_csv(ROOT / "results" / "k562_phase3" / "per_target.csv").target)
    rows = []
    for name, d in SCREENS.items():
        f = ROOT / "results" / d / "per_target.csv"
        if not f.exists():
            continue
        t = pd.read_csv(f)
        parts = [("全部", t)]
        if "genome-wide" in name:
            parts += [("必需（K562 essential 文库）", t[t.target.isin(ess)]), ("非必需", t[~t.target.isin(ess)])]
        for lab, s in parts:
            rows.append(dict(screen=name, subset=lab, metric="r", **summarize(s, "rho", "r_linear", "r_mean")))
            rows.append(dict(screen=name, subset=lab, metric="r_c", **summarize(s, "rho_c", "rc_linear", None)))
    a = pd.DataFrame(rows)
    a.to_csv(OUT / "atlas.csv", index=False)
    lines = ["上限 = √ρ̂（完美模型与观测的期望相关）；η = 线性模型 r / √ρ̂（ρ̂ > 0.1 的扰动）；"
             "超上限 = r > √ρ̂ + 0.05 的比例（应接近 0，检验上限是否成立）"]
    for metric, lab in [("r", "原始 r"), ("r_c", "中心化 r_c（扰动特异部分）")]:
        lines.append(f"\n### {lab}")
        lines.append(f"{'筛选':<32}{'子集':<22}{'n':>6}{'上限中位':>9}{'上限>0.5':>9}{'上限>0.7':>9}"
                     f"{'模型 r 中位':>11}{'r>0.5':>7}{'η 中位':>8}{'超上限':>8}" + ("{:>10}".format("均值基线") if metric == "r" else ""))
        for _, x in a[a.metric == metric].iterrows():
            lines.append(f"{x.screen:<32}{x.subset:<22}{x.n:>6}{x.ceil_med:>9.3f}{x.ceil_gt05:>9.2f}{x.ceil_gt07:>9.2f}"
                         f"{x.r_med:>11.3f}{x.r_gt05:>7.2f}{x.eta_med:>8.2f}{x.above_ceil:>8.3f}"
                         + (f"{x.r_mean_med:>10.3f}" if metric == "r" else ""))
    txt = "\n".join(lines)
    print(txt)
    (OUT / "atlas.txt").write_text(txt + "\n")


if __name__ == "__main__":
    main()
