"""
c3_split_intervals.py —— 第 9 项：按划分的变异（取代把全部重复的测试点合并的 Clopper–Pearson 区间）
输入：results/c3/reps/<数据集>_random.csv（c3_bounds.py 第 6 个参数保存的每次划分结果，random，30 次）
输出：每种方法的覆盖均值与划分间 2.5–97.5% 范围；NCP-xline 相对 SCP 的低信度组覆盖配对差（均值、划分间 95% 范围、
      NCP-xline 更高的划分比例）
运行：.venv/bin/python -I -B code/analysis/c3_split_intervals.py > results/c3/split_intervals.txt
"""
import pathlib

import pandas as pd

R = pathlib.Path(__file__).resolve().parents[2] / "results" / "c3" / "reps"
NAME = {"k562": "K562", "rpe1": "RPE1", "hepg2": "HepG2", "jurkat": "Jurkat", "hct116": "HCT116*", "hek293t": "HEK293T*"}
print("random 划分，30 次；括号内为划分间 2.5–97.5% 范围（每次划分评估 200 个测试扰动，最低信度三分之一约 67 个）")
print(f"{'筛选':<10}{'方法':<12}{'边际覆盖':>22}{'低信度组覆盖':>22}")
for ds, nm in NAME.items():
    d = pd.read_csv(R / f"{ds}_random.csv")
    for m in ["SCP", "NCP-xline", "Rob2-xline", "Oracle-Mond"]:
        x = d[d.method == m]
        print(f"{nm:<10}{m:<12}{x['cov'].mean():>8.3f} ({x['cov'].quantile(.025):.2f}–{x['cov'].quantile(.975):.2f})"
              f"{x.cov_t0.mean():>8.3f} ({x.cov_t0.quantile(.025):.2f}–{x.cov_t0.quantile(.975):.2f})")
    w = d.pivot_table(index="rep", columns="method", values="cov_t0")
    diff = w["NCP-xline"] - w["SCP"]
    print(f"{'':<10}配对差 NCP-xline − SCP（低信度组）：均值 {diff.mean():+.3f}（{diff.quantile(.025):+.2f}–{diff.quantile(.975):+.2f}），"
          f"NCP-xline 更高的划分 {(diff > 0).mean():.0%}")
