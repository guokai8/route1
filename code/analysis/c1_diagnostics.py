"""
c1_diagnostics.py —— C1：没有克隆标记时的随机对半信度诊断，8 个筛选统一报告

每条非靶向 guide（或 guide 对）当作一个"伪扰动"（真值信度 0），对照 = 其余非靶向 guide（两半各自的对照均值）。
报告：
  RH-SB 中位数、≥ 0.5 的比例（Wang 等的"可靠"门槛）
  剂量—反应：Spearman(RH-SB, 细胞数)。克隆数固定时，克隆分量不随细胞数下降、采样噪声下降 → 随机对半信度随细胞数上升
    （Huang 命题 4）；不上升则膨胀不是"克隆数固定"型
  主轴占比：非靶向 guide 响应第 1 主成分的方差占比（低秩背景轴，可用 NTC 回归去掉）
  去掉第 1 主轴后（NTC 回归，主轴只用其余 guide 估计——留一 guide 的近似：先估全体，误差可忽略）的 RH-SB 中位数与 ≥ 0.5 比例
数据：Weissman 4 个（Replogle / Nadig 聚合）、X-Atlas 2 个（批次匹配）、Zhu T 细胞 D1 / D2（静息）
运行：.venv/bin/python -I -B code/analysis/c1_diagnostics.py > results/c1/diagnostics.txt
"""
import pathlib
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import k562_phase3_minimal as p3  # noqa: E402
import reliability_agg as ra  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[2]
MIN_CELLS = 10


def halves_weissman(path, batch=False):
    z = np.load(path, allow_pickle=True)
    S, N = z["S"].astype(float), z["N"].astype(np.int64)
    if batch:
        S = p3.batch_matched(z, S)
    return S, N, z["guide_target"].astype(str) == "non-targeting"


def halves_zhu(path):
    d = ra.AggData(path)
    S = np.stack([d.S[:, ra.R0].sum(1), d.S[:, ra.R1].sum(1)], 1)
    N = np.stack([d.N[:, ra.R0].sum(1), d.N[:, ra.R1].sum(1)], 1)
    return S, N, d.is_ctrl


def pear(a, b):
    a, b = a - a.mean(), b - b.mean()
    return float(a @ b / np.sqrt((a @ a) * (b @ b)))


def diagnose(S, N, is_ntc, return_axis=False, return_guides=False):
    ntc = np.where(is_ntc & (N.min(1) >= MIN_CELLS // 2) & (N.sum(1) >= MIN_CELLS))[0]
    tot0, tot1 = S[ntc, 0].sum(0), S[ntc, 1].sum(0)
    n0, n1 = N[ntc, 0].sum(), N[ntc, 1].sum()
    H = []
    for k in ntc:  # 留一：对照均值不含自己
        c0 = (tot0 - S[k, 0]) / (n0 - N[k, 0])
        c1 = (tot1 - S[k, 1]) / (n1 - N[k, 1])
        H.append((S[k, 0] / N[k, 0] - c0, S[k, 1] / N[k, 1] - c1))
    H = np.array(H)  # (guide, 半, 基因)
    rh = np.array([p3.sb(pear(h0, h1)) for h0, h1 in H])
    X = H.mean(1)
    X = X - X.mean(0)
    sv = np.linalg.svd(X, compute_uv=False)
    pc1 = sv[0] ** 2 / (sv ** 2).sum()
    # NTC 回归：每半分别估第 1 主成分并对齐符号后投影掉
    V = []
    for h in (0, 1):
        Xh = H[:, h] - H[:, h].mean(0)
        v = np.linalg.svd(Xh, full_matrices=False)[2][0]
        V.append(v if not V else v * np.sign(v @ V[0]))
    v = (V[0] + V[1]) / np.linalg.norm(V[0] + V[1])
    rh_c = np.array([p3.sb(pear(h0 - (h0 @ v) * v, h1 - (h1 @ v) * v)) for h0, h1 in H])
    n = N[ntc].sum(1)
    out = dict(n_ntc=len(ntc), cells_med=int(np.median(n)), rh_med=np.median(rh), rh_05=(rh >= 0.5).mean(),
                dose=p3.spearman(rh, n), pc1=pc1, rh_c_med=np.median(rh_c), rh_c_05=(rh_c >= 0.5).mean())
    if return_guides:  # 作图用：每条非靶向 guide 的信度（校正前 / 后）与细胞数
        return out, dict(rh=rh, rh_c=rh_c, n_cells=n)
    if return_axis:  # 模拟用：主轴方向与两半的对照均值
        return out, v, (tot0 / n0, tot1 / n1)
    return out


SCREENS = [
    ("K562 (Replogle)", lambda: halves_weissman(ROOT / "data/replogle2022/k562ess/k562ess_agg.npz")),
    ("RPE1 (Replogle)", lambda: halves_weissman(ROOT / "data/scperturb_agg/rpe1_replogle_agg.npz")),
    ("HepG2 (Nadig)", lambda: halves_weissman(ROOT / "data/scperturb_agg/hepg2_nadig_agg.npz")),
    ("Jurkat (Nadig)", lambda: halves_weissman(ROOT / "data/scperturb_agg/jurkat_nadig_agg.npz")),
    ("HCT116 (X-Atlas)", lambda: halves_weissman(ROOT / "data/xatlas_agg_v2/xatlas_hct116_agg.npz", batch=True)),
    ("HEK293T (X-Atlas)", lambda: halves_weissman(ROOT / "data/xatlas_agg_v2/xatlas_hek293t_agg.npz", batch=True)),
    ("CD4+ T D1 (Zhu)", lambda: halves_zhu(ROOT / "data/zhu2026/extract/D1_Rest_agg.npz")),
    ("CD4+ T D2 (Zhu)", lambda: halves_zhu(ROOT / "data/zhu2026/extract/D2_Rest_agg.npz")),
]

if __name__ == "__main__":
    rows = []
    for name, f in SCREENS:
        rows.append(dict(screen=name, **diagnose(*f())))
        print(f"{name} 完成", file=sys.stderr)
    df = pd.DataFrame(rows)
    df.to_csv(ROOT / "results" / "c1" / "diagnostics.csv", index=False)
    print("单条非靶向 guide（对）作伪扰动（真值 0），留一对照；≥ 10 个细胞")
    print(f"{'筛选':<20}{'n':>6}{'细胞中位':>8}{'RH中位':>8}{'≥0.5':>7}{'剂量ρs':>8}{'PC1占比':>8}{'回归后中位':>10}{'回归后≥0.5':>10}")
    for r in rows:
        print(f"{r['screen']:<20}{r['n_ntc']:>6}{r['cells_med']:>8}{r['rh_med']:>8.3f}{r['rh_05']:>7.1%}{r['dose']:>+8.2f}"
              f"{r['pc1']:>8.3f}{r['rh_c_med']:>10.3f}{r['rh_c_05']:>10.1%}")
