"""
c1_diag_zhu.py —— C1 诊断（无克隆标记时的随机对半信度检查）用于 Zhu 2026 T 细胞聚合文件；只依赖 numpy，可在 Colab 上直接对
extract_zhu_stream.py 的输出运行，避免下载 2.5 GB 的 *_agg.npz。

诊断与 c1_diagnostics.diagnose 完全相同（每条非靶向 guide 作伪扰动，真值信度 0；留一对照；≥ 10 个细胞、每半 ≥ 5）：
  RH-SB 中位数、≥ 0.5 比例、剂量—反应 Spearman(RH-SB, 细胞数)、非靶向响应第 1 主成分方差占比、NTC 回归后的 RH-SB
另加（只有带 TRBC 类别的 T 细胞数据才有）：
  RH-cls：克隆不相交的两半（TRBC 类别 0 vs 1，各自用同类别的留一对照扣除，从而去掉类别差），Spearman–Brown 校正。
  克隆膨胀只进入随机对半、不进入克隆不相交两半 → RH-cls 是"无克隆膨胀"的参照（真值 0）。
输入：<name>_agg.npz（S [guide, 6, P]，下标 = TRBC 类别 × 2 + 随机比特；N [guide, 6]；guide_type）
输出：<out_dir>/c1_zhu_diagnostics.csv（每个样本一行）、<out_dir>/c1_zhu_guides.csv（每条非靶向 guide 一行）
用法：python c1_diag_zhu.py <out_dir> <agg1.npz> [<agg2.npz> ...]
"""
import pathlib
import sys

import numpy as np

MIN_CELLS = 10
R0, R1 = [0, 2, 4], [1, 3, 5]  # 随机比特 0 / 1（合并全部 TRBC 类别）
C0, C1 = [0, 1], [2, 3]  # TRBC 类别 0 / 1（合并两个随机比特）


def sb(r):
    return 2 * r / (1 + r)


def pear(a, b):
    a, b = a - a.mean(), b - b.mean()
    return float(a @ b / np.sqrt((a @ a) * (b @ b)))


def spearman(a, b):
    rank = lambda x: np.argsort(np.argsort(x)).astype(float)  # noqa: E731
    return float(np.corrcoef(rank(a), rank(b))[0, 1])


def loo_halves(S, N, ntc):
    """每条 guide 两半的 delta（留一对照：对照均值不含自己）→ (guide, 半, 基因)。"""
    tot0, tot1 = S[ntc, 0].sum(0), S[ntc, 1].sum(0)
    n0, n1 = N[ntc, 0].sum(), N[ntc, 1].sum()
    return np.array([(S[k, 0] / N[k, 0] - (tot0 - S[k, 0]) / (n0 - N[k, 0]),
                      S[k, 1] / N[k, 1] - (tot1 - S[k, 1]) / (n1 - N[k, 1])) for k in ntc])


def diagnose(S, N, is_ntc):
    """与 c1_diagnostics.diagnose 相同。S [guide, 2, P]，N [guide, 2]。"""
    ntc = np.where(is_ntc & (N.min(1) >= MIN_CELLS // 2) & (N.sum(1) >= MIN_CELLS))[0]
    H = loo_halves(S, N, ntc)
    rh = np.array([sb(pear(h0, h1)) for h0, h1 in H])
    X = H.mean(1)
    X = X - X.mean(0)
    sv = np.linalg.svd(X, compute_uv=False)
    pc1 = sv[0] ** 2 / (sv ** 2).sum()
    V = []
    for h in (0, 1):  # NTC 回归：每半分别估第 1 主成分，对齐符号后取平均方向并投影掉
        Xh = H[:, h] - H[:, h].mean(0)
        v = np.linalg.svd(Xh, full_matrices=False)[2][0]
        V.append(v if not V else v * np.sign(v @ V[0]))
    v = (V[0] + V[1]) / np.linalg.norm(V[0] + V[1])
    rh_c = np.array([sb(pear(h0 - (h0 @ v) * v, h1 - (h1 @ v) * v)) for h0, h1 in H])
    n = N[ntc].sum(1)
    out = dict(n_ntc=len(ntc), cells_med=int(np.median(n)), rh_med=np.median(rh), rh_05=(rh >= 0.5).mean(),
               dose=spearman(rh, n), pc1=pc1, rh_c_med=np.median(rh_c), rh_c_05=(rh_c >= 0.5).mean())
    return out, ntc, dict(rh=rh, rh_c=rh_c, n_cells=n)


def run(path):
    z = np.load(path, allow_pickle=False)
    S6, N6 = z["S"].astype(np.float64), z["N"].astype(np.int64)
    gtype = z["guide_type"].astype(str)
    is_ntc = np.char.find(np.char.lower(gtype), "non") >= 0
    S = np.stack([S6[:, R0].sum(1), S6[:, R1].sum(1)], 1)
    N = np.stack([N6[:, R0].sum(1), N6[:, R1].sum(1)], 1)
    out, ntc, g = diagnose(S, N, is_ntc)
    # 克隆不相交两半：同一批 guide（与随机对半可比），两类别各 ≥ MIN_CELLS // 2 个细胞的才计入
    Sc = np.stack([S6[:, C0].sum(1), S6[:, C1].sum(1)], 1)
    Nc = np.stack([N6[:, C0].sum(1), N6[:, C1].sum(1)], 1)
    ok_all = is_ntc & (Nc.min(1) >= MIN_CELLS // 2)
    Hc = loo_halves(Sc, Nc, np.where(ok_all)[0])
    rc_all = dict(zip(np.where(ok_all)[0], [sb(pear(h0, h1)) for h0, h1 in Hc]))
    g["rh_cls"] = np.array([rc_all.get(k, np.nan) for k in ntc])
    rc = g["rh_cls"][np.isfinite(g["rh_cls"])]
    out.update(n_cls=len(rc), rh_cls_med=np.median(rc) if len(rc) else np.nan,
               rh_cls_05=(rc >= 0.5).mean() if len(rc) else np.nan)
    return out, g


if __name__ == "__main__":
    out_dir = pathlib.Path(sys.argv[1])
    out_dir.mkdir(parents=True, exist_ok=True)
    rows, guides = [], []
    for p in map(pathlib.Path, sys.argv[2:]):
        name = p.name.replace("_agg.npz", "")
        o, g = run(p)
        rows.append(dict(sample=name, **o))
        guides += [f"{name},{a:.6f},{b:.6f},{c},{d:.6f}" for a, b, c, d in zip(g["rh"], g["rh_c"], g["n_cells"], g["rh_cls"])]
        print(f"{name:<13} n={o['n_ntc']:>4} 细胞中位 {o['cells_med']:>4}  RH 中位 {o['rh_med']:.3f}  ≥0.5 {o['rh_05']:6.1%}  "
              f"剂量ρs {o['dose']:+.2f}  PC1 {o['pc1']:.3f}  回归后 {o['rh_c_med']:.3f} / {o['rh_c_05']:5.1%}  "
              f"克隆不相交 {o['rh_cls_med']:.3f} / {o['rh_cls_05']:5.1%}（n={o['n_cls']}）", flush=True)
    keys = list(rows[0])
    (out_dir / "c1_zhu_diagnostics.csv").write_text(
        ",".join(keys) + "\n" + "\n".join(",".join(str(r[k]) for k in keys) for r in rows) + "\n")
    (out_dir / "c1_zhu_guides.csv").write_text("sample,rh,rh_c,n_cells,rh_cls\n" + "\n".join(guides) + "\n")
    print("写出：", out_dir / "c1_zhu_diagnostics.csv", out_dir / "c1_zhu_guides.csv")
