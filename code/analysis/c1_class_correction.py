"""
c1_class_correction.py —— C1：TRBC 类别差校正在真实数据中的作用（Zhu 2026 CD4+ T 细胞，静息，D1 / D2）

背景：Huang（arXiv:2610.32962）用 TRBC1 / TRBC2 把每条 guide 的细胞拆成两个克隆不相交的半，消除克隆膨胀；
但两类 T 细胞本身的表达不同（类别差）。不扣除时，类别差被算进"两半之差"→ 噪声方差被高估 → 信度被低估。
A-cdh2  = 克隆不相交两半，等权平均，不扣类别差（Huang 式拆分 + 解析方差）
A-cdh2cm = 同上，扣除全筛选估计的类别差（本项目的改进，S1 模拟中 |偏差| ≤ 0.014）
检验：(1) 零效应扰动上两者都应 ≈ 0（扣类别差不应制造假信度）；(2) 有效应靶基因上差值；
      (3) 跨供体一致性斜率（独立转导 + 独立供体；理论 ≤ 1，偏低 → 信度被高估，偏高 → 被低估）
运行：.venv/bin/python -I -B code/analysis/c1_class_correction.py > results/c1/class_correction.txt
"""
import pathlib
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import reliability_agg as ra  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[2]
EXT = ROOT / "data" / "zhu2026" / "extract"
SEED, N_PSEUDO = 20261123, 200  # 与 run_zhu_reliability.py 相同，伪靶基因一致


def donor(name, de):
    d = ra.AggData(EXT / f"{name}_agg.npz")
    nk = d.N.sum(1)
    ctrl_all = np.where(d.is_ctrl & (nk > 0))[0]
    pseudo = np.random.default_rng(SEED).choice(ctrl_all, N_PSEUDO, replace=False)
    ctrl = ra.control_stats(d, np.setdiff1d(ctrl_all, pseudo))
    cdiff = ra.class_diff(d, np.where(nk > 0)[0])
    zero = np.zeros_like(cdiff)
    units = [(t, sorted(ks, key=lambda k: d.guides[k]), "target")
             for t, ks in d.targets(min_guides=2).items() if len(ks) == 2 and all(nk[k] > 0 for k in ks)]
    units += [(f"PSEUDO{i:03d}", [pseudo[2 * i], pseudo[2 * i + 1]], "pseudo") for i in range(N_PSEUDO // 2)]
    rows, deltas = [], {}
    for t, ks, kind in units:
        a = ra.estimate_target(d, ks, ctrl, cdiff)
        b = ra.estimate_target(d, ks, ctrl, zero)
        rows.append(dict(target=t, kind=kind, n_cells=int(nk[ks].sum()), **{"A-cdh2cm": a["A-cdh2cm"],
                         "A-cdh2": b["A-cdh2cm"], "G-SB-cls": a["G-SB-cls"], "RH-SB-cls": a["RH-SB-cls"]}))
        deltas[t] = a.get("_delta_cdh2cm")
    df = pd.DataFrame(rows)
    # 类别差的大小：与典型噪声方差相比
    print(f"\n==== {name} ====")
    print(f"类别差 |c|²/4 的基因平均 = {np.mean(cdiff ** 2) / 4:.2e}；对照类别平衡均值方差的基因平均 = {ctrl['var_bal'].mean():.2e}；"
          f"类别差非零（|c| > 0.05）的基因 {np.mean(np.abs(cdiff) > 0.05):.1%}")
    tg = df[df.kind == "target"].merge(de, left_on="target", right_on="target_contrast_gene_name", how="left")
    groups = {"伪靶基因（真值 0）": df[df.kind == "pseudo"], "靶基因不表达（真值≈0）": tg[tg.low_target_gex == True],  # noqa: E712
              "有效应靶基因": tg[(tg.n_total_de_genes >= 10) & (tg.ontarget_significant == True)]}  # noqa: E712
    print(f"{'组':<20}{'n':>6}" + "".join(f"{e:>16}" for e in ["RH-SB-cls", "G-SB-cls", "A-cdh2", "A-cdh2cm"]) + "   A-cdh2cm − A-cdh2 中位")
    for g, sub in groups.items():
        sub = sub[sub["A-cdh2cm"].notna()]
        cells = [f"{sub[e].median():>8.3f} [{(sub[e] >= 0.5).mean():.2f}]" for e in ["RH-SB-cls", "G-SB-cls", "A-cdh2", "A-cdh2cm"]]
        print(f"{g:<20}{len(sub):>6}" + "".join(f"{c:>16}" for c in cells) + f"   {(sub['A-cdh2cm'] - sub['A-cdh2']).median():+.3f}")
    return df.set_index("target"), deltas, d.genes


def cross_slope(dfs, deltas, genes):
    g1, g2 = genes["D1_Rest"], genes["D2_Rest"]
    common = np.intersect1d(g1, g2)
    i1 = np.argsort(g1)[np.searchsorted(g1, common, sorter=np.argsort(g1))]
    i2 = np.argsort(g2)[np.searchsorted(g2, common, sorter=np.argsort(g2))]
    a, b = dfs["D1_Rest"], dfs["D2_Rest"]
    tl = [t for t in a.index.intersection(b.index) if a.loc[t, "kind"] == "target"
          and deltas["D1_Rest"][t] is not None and deltas["D2_Rest"][t] is not None]
    y = np.array([ra.pearson(deltas["D1_Rest"][t][i1], deltas["D2_Rest"][t][i2]) for t in tl])
    rng = np.random.default_rng(SEED)
    print(f"\n==== 跨供体斜率（{len(tl)} 个两供体都可算的靶基因；跨供体相关对 sqrt(ρ̂_D1·ρ̂_D2) 过原点回归，bootstrap 1000 次）====")
    for e in ["RH-SB-cls", "G-SB-cls", "A-cdh2", "A-cdh2cm"]:
        x = np.sqrt(np.clip(a.loc[tl, e].to_numpy(float), 0, None) * np.clip(b.loc[tl, e].to_numpy(float), 0, None))
        ok = np.isfinite(x) & np.isfinite(y)
        xs, ys = x[ok], y[ok]
        bs = [(lambda i: xs[i] @ ys[i] / (xs[i] @ xs[i]))(rng.integers(0, len(ys), len(ys))) for _ in range(1000)]
        print(f"  {e:<10} n={ok.sum():>5}  斜率 {xs @ ys / (xs @ xs):.3f}（95% CI {np.percentile(bs, 2.5):.3f}–{np.percentile(bs, 97.5):.3f}）"
              f"  平均 sqrt(ρ̂ρ̂) {xs.mean():.3f}")


if __name__ == "__main__":
    de = pd.read_csv(ROOT / "data" / "zhu2026" / "suppl" / "DE_stats.suppl_table.csv")
    de = de[de.culture_condition == "Rest"].drop_duplicates("target_contrast_gene_name")
    dfs, deltas, genes = {}, {}, {}
    for name in ["D1_Rest", "D2_Rest"]:
        dfs[name], deltas[name], genes[name] = donor(name, de)
    cross_slope(dfs, deltas, genes)
