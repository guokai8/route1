"""
c1_axis_crosslab.py —— HEK293T 主轴偏移是否跟着 guide 走：跨实验室检验
Weissman 组 4 个筛选与 X-Atlas 共用同一批非靶向 guide 对（同名，96–130 对）。用 HEK293T 非靶向 guide 估计的主轴 v，
把每个 Weissman 筛选中同名 guide 对的响应投影到 v 上（共同读出基因），与 HEK293T 中同一 guide 对的得分相关。
另给出每个筛选自身非靶向 guide 第 1 主成分与 v 的 |cos|，以及该筛选里得分的两半可复现性。
运行：.venv/bin/python -I -B code/analysis/c1_axis_crosslab.py > results/c1/axis_crosslab.txt
"""
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import k562_phase3_minimal as p3  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[2]


def ntc_halves(path, batch=False, min_cells=10):
    z = np.load(path, allow_pickle=True)
    S, N = z["S"].astype(float), z["N"]
    if batch:
        S = p3.batch_matched(z, S)
    ntc = np.where((z["guide_target"].astype(str) == "non-targeting") & (N.min(1) >= min_cells // 2) & (N.sum(1) >= min_cells))[0]
    H = S[ntc] / N[ntc][:, :, None]
    H = H - H.mean(0, keepdims=True)  # 相对非靶向 guide 的平均（等价于减去对照均值）
    return z["guides"].astype(str)[ntc], H, z["genes"].astype(str)


gh, Hh, genes_h = ntc_halves(ROOT / "data/xatlas_agg_v2/xatlas_hek293t_agg.npz", batch=True)
Xh = Hh.mean(1)
v_full = np.linalg.svd(Xh - Xh.mean(0), full_matrices=False)[2][0]
score_h = dict(zip(gh, Xh @ v_full))
print(f"HEK293T：{len(gh)} 个非靶向 guide 对，主轴在 {len(genes_h)} 个读出基因上估计")
rng = np.random.default_rng(0)
for name, p in [("K562", "data/replogle2022/k562ess/k562ess_agg.npz"), ("RPE1", "data/scperturb_agg/rpe1_replogle_agg.npz"),
                ("HepG2", "data/scperturb_agg/hepg2_nadig_agg.npz"), ("Jurkat", "data/scperturb_agg/jurkat_nadig_agg.npz"),
                ("HCT116", "data/xatlas_agg_v2/xatlas_hct116_agg.npz")]:
    g, H, genes = ntc_halves(ROOT / p, batch=(name == "HCT116"))
    common_genes, ia, ib = np.intersect1d(genes_h, genes, return_indices=True)
    v = v_full[ia] / np.linalg.norm(v_full[ia])
    Hc = H[:, :, ib]
    X = Hc.mean(1)
    pc1 = np.linalg.svd(X - X.mean(0), full_matrices=False)[2][0]
    s0, s1, s = Hc[:, 0] @ v, Hc[:, 1] @ v, X @ v
    keep = np.array([x in score_h for x in g])
    a, b = s[keep], np.array([score_h[x] for x in g[keep]])
    r = np.corrcoef(a, b)[0, 1]
    null = [np.corrcoef(a, rng.permutation(b))[0, 1] for _ in range(2000)]
    rel = p3.sb(np.corrcoef(s0, s1)[0, 1])
    print(f"{name:<7} 共同基因 {len(common_genes):>5}，共有 guide 对 {keep.sum():>4}；自身 PC1 与 HEK 主轴 |cos| {abs(pc1 @ v):.2f}；"
          f"得分两半信度 {rel:+.2f}；与 HEK293T 同一 guide 对得分 r = {r:+.3f}（置换 95% [{np.percentile(null, 2.5):+.2f}, {np.percentile(null, 97.5):+.2f}]）")
