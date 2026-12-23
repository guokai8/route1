"""
c1_axis_mechanism.py —— HEK293T 低秩背景轴的来源：guide 特异，还是每次转导各自的克隆 / 细胞状态？
X-Atlas 的 HCT116 与 HEK293T 用同一套 guide 对文库、各自独立转导。
  若偏移由 guide 序列决定（脱靶、guide 本身的效应），同一非靶向 guide 对在两个细胞系中沿主轴的得分应相关；
  若来自每次转导各自的克隆组成或细胞状态，两个细胞系之间不相关。
另做同一细胞系内两半之间得分的相关（上限：这个得分本身有多可复现）。
运行：.venv/bin/python -I -B code/analysis/c1_axis_mechanism.py > results/c1/axis_mechanism.txt
"""
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import k562_phase3_minimal as p3  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[2]


def scores(line):
    z = np.load(ROOT / "data" / "xatlas_agg_v2" / f"xatlas_{line}_agg.npz", allow_pickle=True)
    S, N = p3.batch_matched(z, z["S"].astype(float)), z["N"]
    ntc = np.where((z["guide_target"].astype(str) == "non-targeting") & (N.min(1) >= 10))[0]
    H = S[ntc] / N[ntc][:, :, None]
    H = H - H.mean(0, keepdims=True)
    X = H.mean(1)
    v = np.linalg.svd(X - X.mean(0), full_matrices=False)[2][0]
    return dict(zip(z["guides"].astype(str)[ntc], zip(H[:, 0] @ v, H[:, 1] @ v, X @ v))), v, z["genes"].astype(str)


a, va, ga = scores("hct116")
b, vb, gb = scores("hek293t")
assert np.array_equal(ga, gb)
common = sorted(set(a) & set(b))
sa = np.array([a[g] for g in common])
sb = np.array([b[g] for g in common])
print(f"两细胞系主轴方向的 |cos| = {abs(va @ vb):.3f}（同一套读出基因）")
print(f"共有非靶向 guide 对 {len(common)} 个")
for name, s in [("HCT116", sa), ("HEK293T", sb)]:
    print(f"  {name} 内部：第 0 半与第 1 半的主轴得分 Pearson = {np.corrcoef(s[:, 0], s[:, 1])[0, 1]:+.3f}")
# 跨细胞系：用 HEK293T 的主轴给两个细胞系打分（同一方向），比较同一 guide 对
def proj(d, v):
    return None
print(f"  跨细胞系（各自主轴得分）：Pearson = {np.corrcoef(sa[:, 2], sb[:, 2])[0, 1]:+.3f}，"
      f"Spearman = {p3.spearman(sa[:, 2], sb[:, 2]):+.3f}")
rng = np.random.default_rng(0)
null = [np.corrcoef(sa[:, 2], rng.permutation(sb[:, 2]))[0, 1] for _ in range(2000)]
print(f"  置换零分布 95% 区间 [{np.percentile(null, 2.5):+.3f}, {np.percentile(null, 97.5):+.3f}]")

# 衰减校正：两细胞系各自得分的可复现性（两半相关做 Spearman–Brown）给出跨细胞系相关的上限
ra = p3.sb(np.corrcoef(sa[:, 0], sa[:, 1])[0, 1])
rb = p3.sb(np.corrcoef(sb[:, 0], sb[:, 1])[0, 1])
r_x = np.corrcoef(sa[:, 2], sb[:, 2])[0, 1]
print(f"  合并得分的信度：HCT116 {ra:.2f}，HEK293T {rb:.2f}；跨细胞系相关上限 sqrt = {np.sqrt(ra * rb):.2f}；"
      f"观测 / 上限 = {r_x / np.sqrt(ra * rb):.2f}（可复现的主轴得分中由 guide 决定的比例的估计）")
# 适应度：沿主轴偏移大的 guide 对是否细胞更少（会抵消剂量—反应）
zb = np.load(ROOT / "data" / "xatlas_agg_v2" / "xatlas_hek293t_agg.npz", allow_pickle=True)
nb = dict(zip(zb["guides"].astype(str), zb["N"].sum(1)))
cells = np.array([nb[g] for g in common])
print(f"  HEK293T：Spearman(|主轴得分|, 细胞数) = {p3.spearman(np.abs(sb[:, 2]), cells):+.3f}；"
      f"Spearman(主轴得分, 细胞数) = {p3.spearman(sb[:, 2], cells):+.3f}")

# 作图用：每个共有非靶向 guide 对在两个细胞系中的主轴得分
import pandas as pd  # noqa: E402
pd.DataFrame({"guide_pair": common, "hct116": sa[:, 2], "hek293t": sb[:, 2], "hek293t_cells": cells}).to_csv(
    ROOT / "results" / "c1" / "axis_scores.csv", index=False)
