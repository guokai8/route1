"""
prior_mondrian.py —— 揭盲后的探索性分析：按"是否有同细胞系先验"分组校准（Mondrian）能否修复条件覆盖。

问题（results/prospective/unblind_k562_gwps.txt）：K562 全基因组测试集中，同一基因在 K562 essential 里测过的 662 个
扰动，NCP-nocell 覆盖只有 0.785（有信息 0.47）；没有该先验的 2,027 个为 0.940。边际有效，按先验可得性的条件覆盖失效。
做法：与 prospective.freeze_core 相同的划分、模型与 nocell 尺度；比较
  pooled   NCP-nocell（全部校准扰动一个分位数，即揭盲时的主方法）
  mond     同一尺度，按先验可得性分组各取一个保形分位数（每组有限样本保证：P(e ≤ 上界 | 组) ≥ 1 − α）
  mond-tri 同上，再在分诊子集（ρ̃ > 0.1）上
分组：K562 全基因组 = 有无 x_rho_k562；X-Atlas 全基因组（hct116_gw / hek293t_gw）= 有无任一跨细胞系信度先验
      （必需基因筛选中几乎全部靶点都有先验，无法分组）
同时报告每组校准分数 e / s 的 90% 分位，说明欠覆盖的来源（有先验组的尺度 s 偏小）
运行：.venv/bin/python -I -B code/analysis/prior_mondrian.py [数据集，默认 k562_gwps] [重复次数，默认 0 = 只用冻结划分] [分组规则 any|all]
输出：results/prospective/prior_mondrian_<ds>.txt
"""
import pathlib
import sys
import warnings

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import c3_bounds as c3  # noqa: E402
import c3_data as cd  # noqa: E402
import prospective as pr  # noqa: E402

warnings.filterwarnings("ignore")


def groups_of(d: cd.Data, rule: str = "any") -> np.ndarray:
    """any：有任一必需基因筛选先验（K562 全基因组用 K562 essential）；all：全部先验来源都有（必需基因筛选的次要分层）。"""
    if d.name == "k562_gwps" and rule == "any":
        return np.isfinite(d.df["x_rho_k562"].to_numpy(float))
    xr = [c for c in d.xcols if c.startswith("x_rho_")]
    M = np.isfinite(d.df[xr].to_numpy(float))
    return M.any(1) if rule == "any" else M.all(1)


def run(d: cd.Data, P, B, T, g):
    mf = cd.model_features(d, P, np.r_[B, T], "linear", pr.SEED)
    F = {c: d.df[c].to_numpy(dtype=float) for c in ["rho", "log_cells", "basal", "go_n", "log_eff", *d.xcols]}
    F.update({c: mf[c].to_numpy(dtype=float) for c in mf.columns})
    e, others = F["e"], np.r_[B, T]
    _, nocell = c3.xline_f(d.xcols)
    X = lambda cols: np.column_stack([F[c] for c in cols])  # noqa: E731
    rt = c3.crossfit_on_P(X(nocell), F["rho"], P, others)
    F["rho_t_nocell"] = rt
    s = np.exp(c3.crossfit_on_P(X(["rho_t_nocell"] + c3.MODEL_F + nocell), np.log(e + 1e-6), P, others))
    out = {}
    for tag, keep in [("all", np.ones(len(e), bool)), ("tri", rt > pr.TRIAGE)]:
        Bs, Ts = B[keep[B]], T[keep[T]]
        sc = e[Bs] / s[Bs]
        up_pool = s[Ts] * c3.scp_q(sc)
        qg = {k: c3.scp_q(sc[g[Bs] == k]) for k in (False, True)}
        up_mond = s[Ts] * np.array([qg[k] for k in g[Ts]])
        es = np.quantile(s[P], [1 / 3, 2 / 3])  # 尺度三档 × 先验分层（第二轮审稿 R1-M3）
        cB, cT = np.digitize(s[Bs], es) * 2 + g[Bs], np.digitize(s[Ts], es) * 2 + g[Ts]
        up_ms = s[Ts] * c3.strat_q_multi(sc, cB, cT)
        res = {}
        for name, u in [("pooled", up_pool), ("mond", up_mond), ("mond_scale", up_ms)]:
            cov = e[Ts] <= u
            inf = u < pr.INFO
            res[name] = {"cov": cov.mean(), "info": np.mean(inf), "cov_info": cov[inf].mean() if inf.any() else np.nan,
                         **{f"cov_{k}": cov[g[Ts] == k].mean() for k in (False, True)},
                         **{f"info_{k}": np.mean(u[g[Ts] == k] < pr.INFO) for k in (False, True)}}
        res["q90"] = {k: float(np.quantile(sc[g[Bs] == k], 0.9)) if (g[Bs] == k).any() else np.nan for k in (False, True)}
        res["n"] = {k: int((g[Ts] == k).sum()) for k in (False, True)}
        res["nB"] = {k: int((g[Bs] == k).sum()) for k in (False, True)}
        out[tag] = res
    return out


def main(ds="k562_gwps", reps=0, rule="any"):
    d = cd.load(ds)
    g = groups_of(d, rule)
    if g.all() or not g.any():
        raise SystemExit(f"{ds}：全部靶点都{'有' if g.all() else '没有'}先验，无法分组（全基因组数据集才有两组）")
    if reps == 0:
        splits = [pr.split(len(d.df))]
    else:
        rng = np.random.default_rng(20261207)
        splits = [c3.split(rng, d.df, "random") for _ in range(reps)]
        splits = [(P, B, T) for P, B, T in splits]
    res = [run(d, P, B, T, g) for P, B, T in splits]
    lines = [f"{ds}：{len(d.df)} 个靶基因，分组规则 {rule}，有先验 {g.sum()} 个（{g.mean():.0%}）；"
             f"{'冻结划分（与揭盲相同）' if reps == 0 else f'{reps} 次随机划分'}；探索性（揭盲后提出）"]
    for tag, lab in [("all", "全部靶点"), ("tri", "分诊子集 ρ̃ > 0.1")]:
        m = lambda f: np.mean([f(r[tag]) for r in res])  # noqa: E731
        lines.append(f"\n### {lab}：测试 有先验 {m(lambda r: r['n'][True]):.0f} / 无先验 {m(lambda r: r['n'][False]):.0f}；"
                     f"校准 {m(lambda r: r['nB'][True]):.0f} / {m(lambda r: r['nB'][False]):.0f}")
        lines.append(f"校准分数 e/s 的 90% 分位：有先验 {m(lambda r: r['q90'][True]):.3f}，无先验 {m(lambda r: r['q90'][False]):.3f}")
        lines.append(f"{'方法':<11}{'边际':>7}{'有先验':>8}{'无先验':>8}{'有信息':>8}{'有信息|有先验':>14}{'有信息|无先验':>14}{'有信息的覆盖':>12}")
        for k in ("pooled", "mond", "mond_scale"):
            lines.append(f"{k:<11}{m(lambda r: r[k]['cov']):>7.3f}{m(lambda r: r[k]['cov_True']):>8.3f}"
                         f"{m(lambda r: r[k]['cov_False']):>8.3f}{m(lambda r: r[k]['info']):>8.3f}"
                         f"{m(lambda r: r[k]['info_True']):>14.3f}{m(lambda r: r[k]['info_False']):>14.3f}"
                         f"{np.nanmean([r[tag][k]['cov_info'] for r in res]):>12.3f}")
    txt = "\n".join(lines)
    print(txt)
    suffix = ("" if reps == 0 else f"_r{reps}") + ("" if rule == "any" else f"_{rule}")
    (pr.OUT / f"prior_mondrian_{ds}{suffix}.txt").write_text(txt + "\n")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "k562_gwps", int(sys.argv[2]) if len(sys.argv) > 2 else 0,
         sys.argv[3] if len(sys.argv) > 3 else "any")
