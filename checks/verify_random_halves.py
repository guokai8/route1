"""
verify_random_halves.py —— 核查真实数据中"随机对半信度高估"这一结论的计算正确性与因果解释（2026-11-23）

核查项
  V1 同一批细胞、同一批 lane，只改变"两半是否共享克隆"：
     随机对半（已分类细胞，两半共享克隆） vs TRBC 对半（类别 0 vs 类别 1，两半几乎不共享克隆，对照也按类别匹配）。
     两种拆法的细胞、lane 构成、测序深度分布相同；如果高估来自 lane / 批次 / 归一化，两者应该同样高；
     如果来自克隆共享，只有随机对半高。
  V2 对照拆分方式：对照按细胞随机拆（现有）vs 按对照 guide 拆（对照 guide 之间不共享克隆）。
     检验对照自身的克隆是否贡献了一部分膨胀。
  V3 剂量—反应（Huang 命题 4 与克隆强度 = ICC / K_eff）：在零效应扰动（靶基因不表达）上，
     (a) 随机对半信度应随细胞数增加而升高（噪声随 N 下降、克隆分量不下降）；克隆不相交估计量不应如此；
     (b) 随机对半信度应随克隆集中度升高而升高。克隆集中度用 Huang 的 TRBC1 占比偏离 |z|（每个扰动的细胞
         来自的克隆越少，TRBC1 占比越偏离总体）。
  V4 Spearman-Brown 与单次拆分：我们只有一个随机比特，Wang 等用 100 次拆分的中位数。
     在伪靶基因上用两个独立的"随机"拆法（随机比特 r，与 TRBC 类别无关的组合）检查单次拆分的离散程度。
运行：.venv/bin/python -I -B checks/verify_random_halves.py
"""
import pathlib
import sys

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code" / "analysis"))
import reliability_agg as ra  # noqa: E402

SEED = 20261123


def setup(name):
    d = ra.AggData(ROOT / "data" / "zhu2026" / "extract" / f"{name}_agg.npz")
    nk = d.N.sum(1)
    ctrl_all = np.where(d.is_ctrl & (nk > 0))[0]
    rng = np.random.default_rng(SEED)  # 与 run_zhu_reliability.py 相同的伪靶基因
    pseudo_g = rng.choice(ctrl_all, 200, replace=False)
    ctrl_idx = np.setdiff1d(ctrl_all, pseudo_g)
    return d, nk, ctrl_idx, pseudo_g


def sb(r):
    return ra.spearman_brown(r) if np.isfinite(r) else np.nan


def per_unit(d, ks, ctrl_idx, ctrl_guide_halves, min_cells=3):
    out = {}
    m = lambda kk, codes: d.mean(kk, codes)  # noqa: E731
    # V1：同一批已分类细胞
    a0, na0 = m(ks, ra.R0C)
    a1, na1 = m(ks, ra.R1C)
    c0r, _ = m(ctrl_idx, ra.R0C)
    c1r, _ = m(ctrl_idx, ra.R1C)
    out["RH_cls"] = sb(ra.pearson(a0 - c0r, a1 - c1r)) if min(na0, na1) >= min_cells else np.nan
    t0, nt0 = m(ks, ra.CLS0)
    t1, nt1 = m(ks, ra.CLS1)
    k0, _ = m(ctrl_idx, ra.CLS0)
    k1, _ = m(ctrl_idx, ra.CLS1)
    out["TRBC_half"] = sb(ra.pearson(t0 - k0, t1 - k1)) if min(nt0, nt1) >= min_cells else np.nan
    # V2：全部细胞随机对半，对照按细胞拆 vs 按对照 guide 拆
    b0, _ = m(ks, ra.R0)
    b1, _ = m(ks, ra.R1)
    h0, _ = m(ctrl_idx, ra.R0)
    h1, _ = m(ctrl_idx, ra.R1)
    if b0 is None or b1 is None:
        out.update(RH_ctrl_cell=np.nan, RH_ctrl_guide=np.nan, RH_alt=np.nan, n_cells=int(d.N[ks].sum()))
        return out
    out["RH_ctrl_cell"] = sb(ra.pearson(b0 - h0, b1 - h1))
    g0, _ = m(ctrl_guide_halves[0], ra.ALL)
    g1, _ = m(ctrl_guide_halves[1], ra.ALL)
    out["RH_ctrl_guide"] = sb(ra.pearson(b0 - g0, b1 - g1))
    # V4：第二种与克隆无关的随机拆法：(r=0 且类别 0) ∪ (r=1 且类别 1) ∪ (r=0 且未分类) vs 其余
    alt0, alt1 = [0, 3, 4], [1, 2, 5]
    e0, _ = m(ks, alt0)
    e1, _ = m(ks, alt1)
    f0, _ = m(ctrl_idx, alt0)
    f1, _ = m(ctrl_idx, alt1)
    out["RH_alt"] = sb(ra.pearson(e0 - f0, e1 - f1)) if e0 is not None and e1 is not None else np.nan
    out["n_cells"] = int(d.N[ks].sum())
    return out


def main():
    de = pd.read_csv(ROOT / "data" / "zhu2026" / "suppl" / "DE_stats.suppl_table.csv")
    de = de[de.culture_condition == "Rest"].drop_duplicates("target_contrast_gene_name")
    nonexpr = set(de.loc[de.low_target_gex == True, "target_contrast_gene_name"])  # noqa: E712
    hz = {}
    for name in ["D1", "D2"]:
        h = np.load(ROOT / "data" / "huang2026" / f"cd4_{name}.npz")
        hz[name] = pd.Series(np.abs(h["trbc_z_rest"]), index=h["targets"])
    for name in ["D1_Rest", "D2_Rest"]:
        d, nk, ctrl_idx, pseudo_g = setup(name)
        rng = np.random.default_rng(SEED + 1)
        perm = rng.permutation(ctrl_idx)
        cgh = (perm[: len(perm) // 2], perm[len(perm) // 2:])
        rows = []
        for i in range(100):
            rows.append(dict(unit=f"PSEUDO{i:03d}", kind="pseudo", **per_unit(d, [pseudo_g[2 * i], pseudo_g[2 * i + 1]], ctrl_idx, cgh)))
        for t, ks in d.targets(min_guides=2).items():
            if len(ks) == 2 and t in nonexpr and all(nk[k] > 0 for k in ks):
                rows.append(dict(unit=t, kind="nonexpr", **per_unit(d, ks, ctrl_idx, cgh)))
        df = pd.DataFrame(rows)
        tab = pd.read_csv(ROOT / "results" / "zhu_reliability" / f"{name}_per_target.csv").set_index("target")
        df = df.join(tab[["RH-SB", "G-SB", "A-cdh2cm"]], on="unit")
        print(f"\n==== {name} ====")
        for kind, lab in [("pseudo", "伪靶基因（非靶向 guide 配对）"), ("nonexpr", "靶基因不表达")]:
            s = df[df.kind == kind]
            print(f"[{lab}，n={len(s)}] 中位数 [ρ̂≥0.5 比例]")
            for c, desc in [("RH_cls", "V1 随机对半·已分类细胞（共享克隆）"), ("TRBC_half", "V1 TRBC 对半·同一批细胞（不共享克隆）"),
                            ("RH_ctrl_cell", "V2 随机对半·对照按细胞拆"), ("RH_ctrl_guide", "V2 随机对半·对照按对照 guide 拆"),
                            ("RH_alt", "V4 另一种随机拆法")]:
                v = s[c].dropna()
                print(f"    {desc:<34} {v.median():>7.3f} [{(v >= 0.5).mean():.2f}]  n={len(v)}")
            both = s[["RH_cls", "TRBC_half"]].dropna()
            print(f"    V1 配对差值（随机 − TRBC）中位 {np.median(both.RH_cls - both.TRBC_half):.3f}，"
                  f"随机 > TRBC 的比例 {(both.RH_cls > both.TRBC_half).mean():.2f}（n={len(both)}）")
            if kind == "pseudo":
                r = s[["RH_ctrl_cell", "RH_alt"]].dropna()
                print(f"    V4 两种随机拆法在同一伪靶基因上的相关 {r.RH_ctrl_cell.corr(r.RH_alt):.2f}，"
                      f"差值的 SD {np.std(r.RH_ctrl_cell - r.RH_alt):.3f}")
        s = df[df.kind == "nonexpr"].copy()
        s["absz"] = s.unit.map(hz[name[:2]])
        print("[V3 剂量—反应，靶基因不表达] Spearman 相关（预测：随机对半为正，克隆不相交估计量约 0）")
        for c in ["RH-SB", "G-SB", "A-cdh2cm"]:
            ok = s[[c, "n_cells"]].dropna()
            okz = s[[c, "absz"]].dropna()
            print(f"    {c:<9} vs 细胞数 {ok[c].corr(ok.n_cells, method='spearman'):+.3f}（n={len(ok)}）"
                  f"   vs 克隆集中度 |z| {okz[c].corr(okz.absz, method='spearman'):+.3f}（n={len(okz)}）")
        q = pd.qcut(s.n_cells, 4)
        print("    随机对半中位数按细胞数四分位：", s.groupby(q, observed=True)["RH-SB"].median().round(3).to_dict())


if __name__ == "__main__":
    main()
