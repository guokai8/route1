"""
bound_diagnostics.py —— 第二轮审稿 R1-M3 / M6 / R3-M1：用户真正关心的覆盖与选择指标（主方法 Mond-prior 与标准 SCP）。

每个数据集 30 次随机划分（与 c3_bounds 相同的 split 与特征；种子 20261208），每次在 T2（T 的随机一半）上报告：
  覆盖     实测 ρ̂ 三档（档界取全部靶点）、ρ̃ 三档（档界取 P；ρ̃ 是测量前的量，可以分档校准）
  条件覆盖 上界 < 0.8（"有信息"，保证 r > 0.2）的预测、上界 < 0.5（保证 r > 0.5）的预测中，真实误差不超过上界的比例
  比例     上界 < 0.8、上界 < 0.5 的比例；上界中位
  划分间   低档覆盖与有信息条件覆盖的第 5 百分位（单次校准下用户可能遇到的情形）
  配对差   Mond-prior − SCP 的低档覆盖差（逐划分）的均值与 95% 区间
选择参照（R3-M1）：只按 ρ̃ 排序、取前 k 个（k = 保形选择选中数）时的 FDP 与功效，对比保形选择（nocell 特征、FDR 0.2）
运行：python -I -B code/analysis/bound_diagnostics.py <数据集> [重复次数 30]
输出：results/c3/diagnostics/<ds>.csv（逐划分）与 <ds>.txt
"""
import pathlib
import sys
import warnings

import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import c3_bounds as c3  # noqa: E402
import c3_data as cd  # noqa: E402
import c3_select as cs  # noqa: E402

warnings.filterwarnings("ignore")
ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "c3" / "diagnostics"
METHODS = ["SCP", "NCP-nocell", "Mond-prior", "Mondrian-nocell", "Mond-scale", "Mond-scale-prior", "Rob2-prior", "Oracle-Mond"]


def run_one(rng, d, seed):
    P, B, T = c3.split(rng, d.df, "random")
    mf = cd.model_features(d, P, np.r_[B, T], "linear", seed)
    F = {c: d.df[c].to_numpy(dtype=float, copy=True) for c in ["rho", "log_cells", "basal", "go_n", "log_eff", *d.xcols]}
    F.update({c: mf[c].to_numpy(dtype=float) for c in mf.columns})
    perm = rng.permutation(len(T))
    ups, _ = c3.bounds(F, P, B, T, perm, d.xcols)
    T2 = perm[len(T) // 2:]
    ev = T[T2]
    e, rho, rt = F["e"][ev], F["rho"][ev], F["rho_t_nocell"][ev]
    tb_rho = np.digitize(rho, np.quantile(d.df.rho, [1 / 3, 2 / 3]))
    tb_rt = np.digitize(rt, np.quantile(F["rho_t_nocell"][P], [1 / 3, 2 / 3]))
    row = {}
    for k in METHODS:
        u = ups[k][T2]
        cov = e <= u
        for b in range(3):
            row[f"{k}|rho_t{b}"] = cov[tb_rho == b].mean()
            row[f"{k}|rt_t{b}"] = cov[tb_rt == b].mean() if (tb_rt == b).any() else np.nan
        for thr, lab in [(0.8, "info08"), (0.5, "info05")]:
            m = u < thr
            row[f"{k}|{lab}_frac"] = m.mean()
            row[f"{k}|{lab}_cov"] = cov[m].mean() if m.any() else np.nan
        row[f"{k}|median"] = float(np.median(u[np.isfinite(u)]))
    # 选择：保形（nocell）对 只按 ρ̃ 排序取前 k
    r = 1 - F["e"]
    thr = float(np.median(r[P]))
    good = r[ev] > thr
    _, nocell = c3.xline_f(d.xcols)
    mu = c3.crossfit_on_P(np.column_stack([F[c] for c in c3.MODEL_F + nocell]), r, P, np.r_[B, T])
    sel = cs.bh(cs.conformal_p(mu[B], r[B] <= thr, mu[ev]), cs.Q)
    n = int(sel.sum())
    row.update({"conf|fdp": float((~good[sel]).mean()) if n else 0.0, "conf|power": (sel & good).sum() / max(good.sum(), 1), "conf|n": n})
    for lab, score in [("rank_rt", rt), ("rank_mu", mu[ev])]:
        top = np.zeros(len(ev), bool)
        if n:
            top[np.argsort(-score)[:n]] = True
        row[f"{lab}|fdp"] = float((~good[top]).mean()) if n else 0.0
        row[f"{lab}|power"] = (top & good).sum() / max(good.sum(), 1)
    # ρ̃ > 0.1 直接筛选（Wang et al. 式的阈值规则，无保证）
    m = rt > 0.1
    row["thr_rt|fdp"] = float((~good[m]).mean()) if m.any() else 0.0
    row["thr_rt|power"] = (m & good).sum() / max(good.sum(), 1)
    row["thr_rt|n"] = int(m.sum())
    return row


def main(ds="k562", reps=30):
    OUT.mkdir(parents=True, exist_ok=True)
    d = cd.load(ds)
    rng = np.random.default_rng(20261208)
    t = pd.DataFrame([run_one(rng, d, i) for i in range(reps)])
    t.to_csv(OUT / f"{ds}.csv", index=False)
    q = lambda c: f"{t[c].mean():.3f} (p5 {t[c].quantile(0.05):.3f})"  # noqa: E731
    lines = [f"{ds}：{reps} 次随机划分；评估 T2（约 200 个/次）"]
    lines.append(f"{'方法':<12}{'ρ̂ 低档':>20}{'ρ̂ 中档':>8}{'ρ̂ 高档':>8}{'ρ̃ 低档':>8}{'ρ̃ 中档':>8}{'ρ̃ 高档':>8}"
                 f"{'上界<0.8 比例':>14}{'其覆盖':>22}{'上界<0.5 比例':>14}{'其覆盖':>8}{'上界中位':>9}")
    for k in METHODS:
        lines.append(f"{k:<12}{q(f'{k}|rho_t0'):>20}{t[f'{k}|rho_t1'].mean():>8.3f}{t[f'{k}|rho_t2'].mean():>8.3f}"
                     f"{t[f'{k}|rt_t0'].mean():>8.3f}{t[f'{k}|rt_t1'].mean():>8.3f}{t[f'{k}|rt_t2'].mean():>8.3f}"
                     f"{t[f'{k}|info08_frac'].mean():>14.3f}{q(f'{k}|info08_cov'):>22}{t[f'{k}|info05_frac'].mean():>14.3f}"
                     f"{t[f'{k}|info05_cov'].mean():>8.3f}{t[f'{k}|median'].median():>9.3f}")
    dlt = t["Mond-prior|rho_t0"] - t["SCP|rho_t0"]
    lines.append(f"配对差 Mond-prior − SCP（ρ̂ 低档）：{dlt.mean():.3f} [{dlt.quantile(0.025):.3f}, {dlt.quantile(0.975):.3f}]，"
                 f"为正的划分比例 {(dlt > 0).mean():.2f}")
    lines.append("选择（好预测 = r > P 中位数；FDR 0.2）：" + "；".join(
        f"{lab} FDP {t[f'{lab}|fdp'].mean():.3f}（p95 {t[f'{lab}|fdp'].quantile(0.95):.3f}）功效 {t[f'{lab}|power'].mean():.3f}"
        for lab in ["conf", "rank_rt", "rank_mu", "thr_rt"]) + f"；保形选中 {t['conf|n'].mean():.0f}，ρ̃ > 0.1 选中 {t['thr_rt|n'].mean():.0f}")
    txt = "\n".join(lines)
    print(txt)
    (OUT / f"{ds}.txt").write_text(txt + "\n")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "k562", int(sys.argv[2]) if len(sys.argv) > 2 else 30)
