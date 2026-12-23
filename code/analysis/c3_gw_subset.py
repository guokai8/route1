"""
c3_gw_subset.py —— 审稿意见 R2-M3 的补救分析：全基因组靶点集合中，只对"预计有可测效应"的扰动给出上界与选择。

问题：全基因组 X-Atlas 中多数敲低几乎无转录效应（ρ̂ 中位 0.04–0.07），信度感知校准在全部靶点上几乎没有增益，
      且使高信度三分之一覆盖下降（results/c3/gw/bounds_*_gw.txt）。
做法（严格前瞻，不用测试扰动的任何测量）：每次划分在训练池 P 上拟合预测信度 ρ̃（nocell 先验：设计、GO / 嵌入近邻、
      跨细胞系信度 / 效应 / 细胞数 / 误差，不含目标筛选自己的细胞数），对 B、T 用同一模型给出 ρ̃，
      只保留 ρ̃ > 阈值的校准与测试扰动。筛选规则是 P 上拟合的 x 的函数，对 B、T 一视同仁，所以筛选后的 B、T 仍可交换，
      分裂保形在子集上仍有效。
报告（每个阈值）：保留比例、子集内实测 ρ̂ 中位、标准 / 前瞻 / Γ = 2 / oracle 的边际与三档覆盖、有信息比例、AUGRC，
      以及保形选择（目标：训练池中 r 的中位数；model 与 nocell 特征）
运行：python -I -B code/analysis/c3_gw_subset.py hct116_gw [重复次数 30] [阈值 0.1,0.2] [校准,测试 扰动数，如 2500,2000]
输出：results/c3/gw/subset_<ds>.txt（指定校准 / 测试数时为 subset_<ds>_b<校准>.txt）
      默认 B = 500、T = 400 时子集校准只有约 50–90 个，覆盖估计噪声大；全基因组有 1 万多个靶点，可放大 B、T。
"""
import pathlib
import sys
import warnings

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import c3_bounds as c3  # noqa: E402
import c3_data as cd  # noqa: E402
import c3_select as cs  # noqa: E402
import k562_phase3_minimal as p3  # noqa: E402

warnings.filterwarnings("ignore")
ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "c3" / "gw"  # 冒烟测试时可用非全基因组数据集
METHODS = ["SCP", "NCP-model", "NCP-nocell", "Rob2-nocell", "CQR-nocell", "Oracle-Mond"]


def run_one(rng, d, rep, thrs):
    P, B, T = c3.split(rng, d.df, "random")
    others = np.r_[B, T]
    mf = cd.model_features(d, P, others, "linear", rep)
    F = {c: d.df[c].to_numpy(dtype=float) for c in ["rho", "log_cells", "basal", "go_n", "log_eff", *d.xcols]}
    F.update({c: mf[c].to_numpy(dtype=float) for c in mf.columns})
    _, nocell = c3.xline_f(d.xcols)
    X = np.column_stack([F[c] for c in nocell])
    rt = c3.crossfit_on_P(X, F["rho"], P, others)  # 前瞻预测信度（P 上拟合）
    out = {}
    qall = np.quantile(d.df.rho, [1 / 3, 2 / 3])
    for thr in thrs:
        Bs, Ts = B[rt[B] > thr], T[rt[T] > thr]
        if len(Bs) < 30 or len(Ts) < 30:
            continue
        perm = rng.permutation(len(Ts))
        ups, _ = c3.bounds(dict(F), P, Bs, Ts, perm, d.xcols)
        T2 = perm[len(Ts) // 2:]
        ev = Ts[T2]
        e = F["e"][ev]
        rho_ev = F["rho"][ev]
        qs = np.quantile(F["rho"][Ts], [1 / 3, 2 / 3])  # 子集内三档
        rb = np.digitize(rho_ev, qs)
        res = {"_keep": len(Ts) / len(T), "_rho_med": float(np.median(F["rho"][Ts])),
               "_rho_med_all": float(np.median(F["rho"][T])), "_frac_rho01": float(np.mean(F["rho"][Ts] > 0.1)),
               "_n_cal": len(Bs), "_n_test": len(T2)}
        for k in METHODS:
            u = ups[k][T2]
            cov = e <= u
            res[k] = dict(cov=cov.mean(), **{f"t{b}": cov[rb == b].mean() if (rb == b).any() else np.nan for b in range(3)},
                          info=np.mean(u < 0.8), width=np.median(u[np.isfinite(u)]), augrc=p3.augrc(-u, e))
        # 选择：子集内，目标 = P 中 r 的中位数（与主分析相同的相对阈值）
        r = 1 - F["e"]
        thr_r = float(np.median(r[P]))
        good = r[Ts] > thr_r
        for name, cols in {"model": c3.MODEL_F, "nocell": c3.MODEL_F + nocell}.items():
            mu = c3.crossfit_on_P(np.column_stack([F[c] for c in cols]), r, P, np.r_[Bs, Ts])
            sel = cs.bh(cs.conformal_p(mu[Bs], r[Bs] <= thr_r, mu[Ts]), cs.Q)
            res[f"sel-{name}"] = dict(fdp=(~good[sel]).mean() if sel.any() else 0.0,
                                      power=(sel & good).sum() / max(good.sum(), 1), n_sel=int(sel.sum()), n_good=int(good.sum()))
        out[thr] = res
    return out


def main(ds="hct116_gw", reps=30, thrs="0.1,0.2", sizes=""):
    OUT.mkdir(parents=True, exist_ok=True)
    suffix = ""
    if sizes:
        c3.N_B, c3.N_T = (int(x) for x in sizes.split(","))
        suffix = f"_b{c3.N_B}"
    thrs = [float(t) for t in thrs.split(",")]
    d = cd.load(ds)
    rng = np.random.default_rng(20261205)
    res = [run_one(rng, d, i, thrs) for i in range(reps)]
    lines = [f"{ds}：{len(d.df)} 个靶基因；全部靶点实测 ρ̂ 中位 {d.df.rho.median():.3f}；子集 = 前瞻预测信度 ρ̃ > 阈值（P 上拟合）；{reps} 次随机划分；B = {c3.N_B}、T = {c3.N_T}"]
    for thr in thrs:
        rr = [x[thr] for x in res if thr in x]
        if not rr:
            lines.append(f"\n阈值 {thr}：子集太小，跳过")
            continue
        g = lambda k: np.mean([x[k] for x in rr])  # noqa: E731
        lines.append(f"\n### 阈值 ρ̃ > {thr}（{len(rr)} 次）：保留测试扰动 {g('_keep'):.0%}；子集实测 ρ̂ 中位 {g('_rho_med'):.3f}"
                     f"（全部 {g('_rho_med_all'):.3f}），子集中 ρ̂ > 0.1 的比例 {g('_frac_rho01'):.0%}；校准 {g('_n_cal'):.0f}、评估 {g('_n_test'):.0f} 个/次")
        lines.append(f"{'方法':<12}{'边际':>7}{'低档':>7}{'中档':>7}{'高档':>7}{'有信息':>8}{'上界中位':>9}{'AUGRC':>8}{'低档SE':>8}")
        for k in METHODS:
            v = {m: np.array([x[k][m] for x in rr], float) for m in rr[0][k]}
            lines.append(f"{k:<12}{v['cov'].mean():>7.3f}{np.nanmean(v['t0']):>7.3f}{np.nanmean(v['t1']):>7.3f}{np.nanmean(v['t2']):>7.3f}"
                         f"{v['info'].mean():>8.2f}{np.median(v['width']):>9.3f}{v['augrc'].mean():>8.3f}"
                         f"{np.nanstd(v['t0'], ddof=1) / np.sqrt(len(rr)):>8.3f}")
        for k in ["sel-model", "sel-nocell"]:
            v = {m: np.array([x[k][m] for x in rr], float) for m in rr[0][k]}
            lines.append(f"选择 {k[4:]:<7} FDP {v['fdp'].mean():.3f} ± {v['fdp'].std(ddof=1) / np.sqrt(len(rr)):.3f}  "
                         f"功效 {v['power'].mean():.3f}  选中 {v['n_sel'].mean():.1f} / 好预测 {v['n_good'].mean():.1f}")
    txt = "\n".join(lines)
    print(txt)
    (OUT / f"subset_{ds}{suffix}.txt").write_text(txt + "\n")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "hct116_gw", int(sys.argv[2]) if len(sys.argv) > 2 else 30,
         sys.argv[3] if len(sys.argv) > 3 else "0.1,0.2", sys.argv[4] if len(sys.argv) > 4 else "")
