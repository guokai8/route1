"""
ceiling_crossexp.py —— 第二轮审稿 R2-M3：用两次独立实验直接检验上限 √ρ̂。

K562 essential 与 K562 全基因组（Replogle 2022）是同一细胞系、分别转导和测序的两次实验，共享约 1,800 个靶基因。
测量模型下，两次观测响应之间的相关期望为 √(ρ̂₁ ρ̂₂)（两者的真实响应相同时）。
这相当于用"另一次实验的测量"作为预测——任何模型在本实验上所能达到的最好水平（加上它自己的测量噪声）。
做法：在两个筛选共有的读出基因上重新计算每个共享靶基因的响应与两半信度（与主分析相同：去掉靶基因本身，对照按半拆分），
  r_cross = Pearson(Δ_ess, Δ_gw)；预期 = √(ρ̂_ess ρ̂_gw)。按预期分箱报告 r_cross 的均值，及 r_cross 对预期的回归斜率。
  中心化版本：两边各减去本筛选全部靶基因的平均响应。
运行：python -I -B code/analysis/ceiling_crossexp.py
输出：results/ceiling/crossexp.csv、crossexp.txt
"""
import pathlib
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import k562_phase3_minimal as p3  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "ceiling"
FILES = {"ess": ROOT / "data" / "replogle2022" / "k562ess" / "k562ess_agg.npz",
         "gw": ROOT / "data" / "replogle2022" / "k562gwps" / "k562gwps_agg.npz"}


def responses(path, genes_keep):
    df, D, H0, H1, genes, _ = p3.load(path)
    first = {}
    for i, gname in enumerate(genes):
        first.setdefault(gname, i)
    col = np.array([first[gname] for gname in genes_keep])
    keep = df.target.isin(genes_keep).to_numpy() & np.isfinite(H0).all(1) & np.isfinite(H1).all(1)
    return df[keep].reset_index(drop=True), D[keep][:, col], H0[keep][:, col], H1[keep][:, col]


def corr_masked(A, B, mask):
    out = np.empty(len(A))
    for i in range(len(A)):
        a, b = A[i][mask[i]], B[i][mask[i]]
        a, b = a - a.mean(), b - b.mean()
        out[i] = a @ b / np.sqrt((a @ a) * (b @ b))
    return out


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    def uniq(f):  # 读出基因名唯一的那些（少数基因名重复，去掉）
        v = pd.Series(np.load(f, allow_pickle=True)["genes"].astype(str))
        return set(v[~v.duplicated(keep=False)])
    g = [uniq(f) for f in FILES.values()]
    common = sorted(g[0] & g[1])
    a = responses(FILES["ess"], common)
    b = responses(FILES["gw"], common)
    shared = sorted(set(a[0].target) & set(b[0].target))
    ia = a[0].reset_index().set_index("target").loc[shared, "index"].to_numpy()
    ib = b[0].reset_index().set_index("target").loc[shared, "index"].to_numpy()
    gpos = pd.Index(common).get_indexer(shared)
    mask = np.ones((len(shared), len(common)), bool)
    mask[np.arange(len(shared)), gpos] = False
    rows = {}
    for lab, ca, cb in [("raw", 0, 0), ("centred", a[1].mean(0), b[1].mean(0))]:
        Da, Db = a[1][ia] - ca, b[1][ib] - cb
        ra = p3.sb(corr_masked(a[2][ia] - (a[2].mean(0) if lab == "centred" else 0), a[3][ia] - (a[3].mean(0) if lab == "centred" else 0), mask))
        rb = p3.sb(corr_masked(b[2][ib] - (b[2].mean(0) if lab == "centred" else 0), b[3][ib] - (b[3].mean(0) if lab == "centred" else 0), mask))
        rows[lab] = pd.DataFrame(dict(target=shared, rho_ess=ra, rho_gw=rb, r_cross=corr_masked(Da, Db, mask),
                                      expected=np.sqrt(np.clip(ra, 0, 1) * np.clip(rb, 0, 1)), version=lab))
    t = pd.concat(rows.values())
    t.to_csv(OUT / "crossexp.csv", index=False)
    lines = [f"K562 essential 对 K562 全基因组：共享靶基因 {len(shared)} 个，共有读出基因 {len(common)} 个；"
             f"预期 = √(ρ̂_ess ρ̂_gw)（测量模型下两次独立测量的期望相关）"]
    for lab, d in rows.items():
        x, y = d.expected.to_numpy(), d.r_cross.to_numpy()
        slope = float(np.polyfit(x, y, 1)[0])
        lines.append(f"\n### {lab}：r_cross 中位 {np.median(y):.3f}，预期中位 {np.median(x):.3f}；回归斜率 {slope:.2f}（理想 1），"
                     f"Pearson(r_cross, 预期) {np.corrcoef(x, y)[0, 1]:.2f}；r_cross > 预期 + 0.05 的比例 {np.mean(y > x + 0.05):.3f}")
        bins = pd.cut(d.expected, [-0.01, 0.2, 0.4, 0.6, 0.8, 1.0])
        g = d.groupby(bins, observed=True).agg(n=("r_cross", "size"), expected=("expected", "mean"), observed=("r_cross", "mean"))
        lines.append("按预期分箱：" + "；".join(f"{k}: n {int(v.n)}，预期 {v.expected:.2f}，观测 {v.observed:.2f}" for k, v in g.iterrows()))
    txt = "\n".join(lines)
    print(txt)
    (OUT / "crossexp.txt").write_text(txt + "\n")


if __name__ == "__main__":
    main()
