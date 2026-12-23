"""
xatlas_ntc_axis.py —— X-Atlas 非靶向 guide delta 的主成分诊断（NTC 回归的依据）
批次匹配后，每个非靶向 guide 对（≥ 10 个细胞）的两半合并 delta 做 SVD：报告前 5 个主成分的方差占比、两半第 1 主成分方向的余弦，
以及第 1 主成分载荷绝对值最大的 15 个基因。
运行：.venv/bin/python -I -B code/analysis/xatlas_ntc_axis.py > results/c3/xatlas_ntc_axis.txt
"""
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from k562_phase3_minimal import batch_matched  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[2]
for line in ["hct116", "hek293t"]:
    z = np.load(ROOT / "data" / "xatlas_agg_v2" / f"xatlas_{line}_agg.npz", allow_pickle=True)
    S, N = batch_matched(z, z["S"].astype(np.float64)), z["N"]
    genes = z["genes"].astype(str)
    ntc = np.where((z["guide_target"].astype(str) == "non-targeting") & (N.sum(1) >= 10))[0]
    X = S[ntc].sum(1) / N[ntc].sum(1)[:, None]
    X = X - X.mean(0)
    _, sv, Vt = np.linalg.svd(X, full_matrices=False)
    var = sv ** 2 / (sv ** 2).sum()
    V = []
    for h in (0, 1):
        Xh = S[ntc, h] / np.maximum(N[ntc, h, None], 1)
        V.append(np.linalg.svd(Xh - Xh.mean(0), full_matrices=False)[2][0])
    top = np.argsort(-np.abs(Vt[0]))[:15]
    print(f"{line}：非靶向 guide 对 {len(ntc)} 个；前 5 个主成分方差占比 {np.round(var[:5], 3).tolist()}；"
          f"两半第 1 主成分余弦 |cos| = {abs(V[0] @ V[1]):.3f}")
    print("  第 1 主成分载荷最大的基因：" + ", ".join(f"{genes[i]} ({Vt[0, i]:+.3f})" for i in top))
