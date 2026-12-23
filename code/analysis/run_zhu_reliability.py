"""
run_zhu_reliability.py —— 阶段 2：Zhu 2026 CD4+ T 细胞（静息态）真实数据上的逐扰动信度估计与检验。

输入：data/zhu2026/extract/<donor>_agg.npz（extract_zhu_stream.py 的输出）
      data/zhu2026/suppl/DE_stats.suppl_table.csv（Zhu 的逐靶基因 DE 统计，用 low_target_gex、n_total_de_genes 等）
输出：results/zhu_reliability/<donor>_per_target.csv（每个靶基因 / 伪靶基因一行）
      results/zhu_reliability/cross_donor.csv（D1 与 D2 共有靶基因的跨供体相关）
      results/zhu_reliability/run.log（由调用方 tee）

设计
  对照：非靶向 guide。固定种子随机取 200 条，两两配成 100 个"伪靶基因"（真值信度 0），其余作对照池。
  靶基因：恰有 2 条 guide 的靶基因。
  估计量：RH-SB（全部细胞随机对半）、RH-SB-cls（只用已分类细胞的随机对半）、G-SB（sgRNA 对半）、A-naive、A-cdh2cm。
运行：.venv/bin/python -I -B code/analysis/run_zhu_reliability.py
"""
import logging
import pathlib
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import reliability_agg as ra  # noqa: E402

logger = logging.getLogger(__name__)
ROOT = pathlib.Path(__file__).resolve().parents[2]
EXT = ROOT / "data" / "zhu2026" / "extract"
OUT = ROOT / "results" / "zhu_reliability"
SEED, N_PSEUDO_GUIDES = 20261123, 200
EST = ["RH-half", "RH-SB", "RH-SB-cls", "G-half", "G-SB", "G-SB-cls", "A-naive", "A-cdh2cm"]


def run_donor(name: str):
    t0 = time.time()
    d = ra.AggData(EXT / f"{name}_agg.npz")
    nk = d.N.sum(1)
    ctrl_all = np.where(d.is_ctrl & (nk > 0))[0]
    rng = np.random.default_rng(SEED)
    pseudo_g = rng.choice(ctrl_all, N_PSEUDO_GUIDES, replace=False)
    ctrl_idx = np.setdiff1d(ctrl_all, pseudo_g)
    ctrl = ra.control_stats(d, ctrl_idx)
    cdiff = ra.class_diff(d, np.where(nk > 0)[0])
    logger.info("%s：对照池 %d 条 guide / %d 细胞；伪靶基因 %d 个；载入与对照统计 %.0fs",
                name, len(ctrl_idx), ctrl["n"], N_PSEUDO_GUIDES // 2, time.time() - t0)
    units = [(t, sorted(ks, key=lambda k: d.guides[k]), "target")
             for t, ks in d.targets(min_guides=2).items() if len(ks) == 2 and all(nk[k] > 0 for k in ks)]
    units += [(f"PSEUDO{i:03d}", [pseudo_g[2 * i], pseudo_g[2 * i + 1]], "pseudo") for i in range(N_PSEUDO_GUIDES // 2)]
    rows, deltas = [], {}
    for j, (t, ks, kind) in enumerate(units):
        r = ra.estimate_target(d, ks, ctrl, cdiff)
        n_cls = int(d.N[ks][:, 0:4].sum())
        rows.append(dict(target=t, kind=kind, n_cells=int(nk[ks].sum()), n_cls=n_cls,
                         n_g1=int(nk[ks[0]]), n_g2=int(nk[ks[1]]),
                         delta_norm=float(np.linalg.norm(r["_delta"])), **{e: r[e] for e in EST}))
        deltas[t] = (r["_delta"], r.get("_delta_cdh2cm"))
        if j % 2000 == 0:
            logger.info("  %d / %d，%.0fs", j, len(units), time.time() - t0)
    df = pd.DataFrame(rows)
    df.to_csv(OUT / f"{name}_per_target.csv", index=False)
    return df, deltas, d.genes


def summarize(name, df, de):
    tg = df[df.kind == "target"].merge(de, left_on="target", right_on="target_contrast_gene_name", how="left")
    groups = {
        "伪靶基因（非靶向 guide 配对，真值 0）": df[df.kind == "pseudo"],
        "靶基因不表达（Zhu low_target_gex）": tg[tg.low_target_gex == True],  # noqa: E712
        "有效应靶基因（≥10 个 DE 基因且敲低显著）": tg[(tg.n_total_de_genes >= 10) & (tg.ontarget_significant == True)],  # noqa: E712
        "全部靶基因": tg,
    }
    print(f"\n==== {name}：中位数 [ρ̂ ≥ 0.5 的比例]（A-cdh2cm 可算的比例） ====")
    print(f"{'组':<34}{'n':>6}" + "".join(f"{e:>14}" for e in ["RH-SB", "RH-SB-cls", "G-SB", "G-SB-cls", "A-naive", "A-cdh2cm"]))
    for g, sub in groups.items():
        cells = []
        for e in ["RH-SB", "RH-SB-cls", "G-SB", "G-SB-cls", "A-naive", "A-cdh2cm"]:
            v = sub[e].dropna()
            cells.append(f"{v.median():>7.3f} [{(v >= 0.5).mean():.2f}]" if len(v) else f"{'—':>14}")
        print(f"{g:<34}{len(sub):>6}" + "".join(f"{c:>14}" for c in cells)
              + f"   （A-cdh2cm 可算 {sub['A-cdh2cm'].notna().mean():.2f}）")
    return tg


def cross_donor(dfs, deltas, genes):
    """D1 与 D2 共有靶基因：跨供体相关（独立转导、独立供体），与各估计量的 sqrt(rho1*rho2) 比较。"""
    g1, g2 = genes["D1_Rest"], genes["D2_Rest"]
    common = np.intersect1d(g1, g2)
    i1 = np.searchsorted(g1, common, sorter=np.argsort(g1))
    i1 = np.argsort(g1)[i1]
    i2 = np.argsort(g2)[np.searchsorted(g2, common, sorter=np.argsort(g2))]
    a, b = dfs["D1_Rest"].set_index("target"), dfs["D2_Rest"].set_index("target")
    tl = [t for t in a.index.intersection(b.index) if a.loc[t, "kind"] == "target"]
    rows = []
    for t in tl:
        (d1, c1), (d2, c2) = deltas["D1_Rest"][t], deltas["D2_Rest"][t]
        rows.append(dict(target=t, cross=ra.pearson(d1[i1], d2[i2]),
                         cross_cls=ra.pearson(c1[i1], c2[i2]) if c1 is not None and c2 is not None else np.nan,
                         **{f"{e}_D1": a.loc[t, e] for e in ["RH-SB", "RH-SB-cls", "G-SB", "G-SB-cls", "A-cdh2cm"]},
                         **{f"{e}_D2": b.loc[t, e] for e in ["RH-SB", "RH-SB-cls", "G-SB", "G-SB-cls", "A-cdh2cm"]}))
    cd = pd.DataFrame(rows)
    cd.to_csv(OUT / "cross_donor.csv", index=False)
    print(f"\n==== 跨供体检验：{len(cd)} 个共有靶基因，面板交集 {len(common)} 个基因 ====")
    print("比值 = 跨供体相关 / sqrt(ρ̂_D1 · ρ̂_D2)。理论上 ≤ 1（供体 × 扰动交互只会让它更小）；")
    print("中位数明显 > 1 说明估计量低估信度，明显 < 1 可能是高估或存在供体特异效应。只用两个供体 ρ̂ 都 ≥ 0.3 的靶基因。")
    for e, cc in [("RH-SB", "cross"), ("RH-SB-cls", "cross_cls"), ("G-SB", "cross"), ("A-cdh2cm", "cross_cls")]:
        m = (cd[f"{e}_D1"] >= 0.3) & (cd[f"{e}_D2"] >= 0.3) & cd[cc].notna()
        ratio = cd.loc[m, cc] / np.sqrt(cd.loc[m, f"{e}_D1"] * cd.loc[m, f"{e}_D2"])
        print(f"  {e:<10} n={m.sum():>5}  跨供体相关中位 {cd.loc[m, cc].median():.3f}  比值中位 {ratio.median():.3f}"
              f"（25%–75% {ratio.quantile(.25):.2f}–{ratio.quantile(.75):.2f}）  比值>1 的比例 {(ratio > 1).mean():.2f}")
    print("\n汇总斜率（不设门槛）：跨供体相关对 sqrt(max(ρ̂_D1,0)·max(ρ̂_D2,0)) 过原点回归，按靶基因 bootstrap 1000 次。")
    print("  理论上 ≤ 1；> 1 表示信度被低估。只用两种 delta 都可算的同一批靶基因（公平比较）。")
    rng = np.random.default_rng(SEED)
    both = cd["cross_cls"].notna() & cd["A-cdh2cm_D1"].notna() & cd["A-cdh2cm_D2"].notna()
    for e, cc in [("RH-SB", "cross"), ("G-SB", "cross"), ("RH-SB-cls", "cross_cls"), ("G-SB-cls", "cross_cls"),
                  ("A-cdh2cm", "cross_cls")]:
        m = both & cd[f"{e}_D1"].notna() & cd[f"{e}_D2"].notna()
        y = cd.loc[m, cc].to_numpy()
        x = np.sqrt(np.clip(cd.loc[m, f"{e}_D1"], 0, None) * np.clip(cd.loc[m, f"{e}_D2"], 0, None)).to_numpy()
        slope = (x @ y) / (x @ x)
        bs = []
        for _ in range(1000):
            i = rng.integers(0, len(y), len(y))
            bs.append((x[i] @ y[i]) / (x[i] @ x[i]))
        print(f"  {e:<10} n={m.sum():>5}  斜率 {slope:.3f}（95% CI {np.percentile(bs, 2.5):.3f}–{np.percentile(bs, 97.5):.3f}）"
              f"  平均 sqrt(ρ̂ρ̂) {x.mean():.3f}  平均跨供体相关 {y.mean():.3f}")
    return cd


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    OUT.mkdir(parents=True, exist_ok=True)
    de = pd.read_csv(ROOT / "data" / "zhu2026" / "suppl" / "DE_stats.suppl_table.csv")
    de = de[de.culture_condition == "Rest"].drop_duplicates("target_contrast_gene_name")
    dfs, deltas, genes = {}, {}, {}
    for name in ["D1_Rest", "D2_Rest"]:
        dfs[name], deltas[name], genes[name] = run_donor(name)
        summarize(name, dfs[name], de)
    cross_donor(dfs, deltas, genes)
