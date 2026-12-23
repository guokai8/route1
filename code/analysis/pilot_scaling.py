"""
pilot_scaling.py —— 实验设计问题：试点要测多少扰动，信度感知的上界与选择才可用？（K562 全基因组，7,684 个靶基因）

划分：测试集 T 固定为 2,000 个随机靶基因（每次重复重新抽）；从其余靶基因中抽训练池 P（n_P）和校准集 B（n_B）。
网格：n_P ∈ {250, 500, 1000, 2000, 4000} × n_B ∈ {250, 1000}，每格 REPS 次。
每次划分在 P 上重新训练线性模型、拟合 ρ̃（nocell 先验）与误差尺度；在 T 上评估：
  模型        线性模型 r 中位
  ρ̃           Spearman(ρ̃, ρ̂)
  上界        SCP / NCP-nocell / Mond-prior（NCP-nocell 尺度，按"有无 K562 essential 先验"分组校准）的
              边际覆盖、按 T 内实测 ρ̂ 三档的低档覆盖、有先验组覆盖、有信息比例（上界 < 0.8）
  选择        好预测 = r > P 中 r 的中位数；FDR 0.2；model 与 nocell 特征的 FDP、功效
运行：python -I -B code/analysis/pilot_scaling.py [REPS，默认 5]
输出：results/prospective/pilot_scaling.csv（每次划分一行）与 pilot_scaling.txt（汇总）
"""
import pathlib
import sys
import warnings

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import c3_bounds as c3  # noqa: E402
import c3_data as cd  # noqa: E402
import c3_select as cs  # noqa: E402
import prospective as pr  # noqa: E402

warnings.filterwarnings("ignore")
N_T = 2000
GRID_P = (250, 500, 1000, 2000, 4000)
GRID_B = (250, 1000)


def one(d, g, P, B, T, rng):
    mf = cd.model_features(d, P, np.r_[B, T], "linear", int(rng.integers(1 << 30)))
    F = {c: d.df[c].to_numpy(dtype=float) for c in ["rho", "log_cells", "basal", "go_n", "log_eff", *d.xcols]}
    F.update({c: mf[c].to_numpy(dtype=float) for c in mf.columns})
    F0 = dict(F)
    ups, _ = c3.bounds(F, P, B, T, rng.permutation(len(T)), d.xcols)
    e, rho = F0["e"], F0["rho"]
    # Mond-prior：与 NCP-nocell 相同的尺度 s（由 NCP-nocell 上界反推 s[T]；B 上重新拟合同一尺度）
    _, nocell = c3.xline_f(d.xcols)
    X = lambda cols: np.column_stack([F[c] for c in cols])  # noqa: E731
    s = np.exp(c3.crossfit_on_P(X(["rho_t_nocell"] + c3.MODEL_F + nocell), np.log(e + 1e-6), P, np.r_[B, T]))
    sc = e[B] / s[B]
    qg = {k: c3.scp_q(sc[g[B] == k]) if (g[B] == k).sum() >= 20 else c3.scp_q(sc) for k in (False, True)}
    ups["Mond-prior"] = s[T] * np.array([qg[k] for k in g[T]])
    tb = np.digitize(rho[T], np.quantile(rho[T], [1 / 3, 2 / 3]))
    row = dict(n_P=len(P), n_B=len(B), r_med=float(np.median(1 - e[T])),
               rho_spearman=float(spearmanr(F["rho_t_nocell"][T], rho[T])[0]))
    for k in ("SCP", "NCP-nocell", "Mond-prior"):
        u = ups[k]
        cov = e[T] <= u
        row.update({f"{k}|cov": cov.mean(), f"{k}|low": cov[tb == 0].mean(), f"{k}|prior": cov[g[T]].mean(),
                    f"{k}|info": np.mean(u < pr.INFO)})
    r = 1 - e
    thr = float(np.median(r[P]))
    good = r[T] > thr
    for name, cols in {"model": c3.MODEL_F, "nocell": c3.MODEL_F + nocell}.items():
        mu = c3.crossfit_on_P(X(cols), r, P, np.r_[B, T])
        sel = cs.bh(cs.conformal_p(mu[B], r[B] <= thr, mu[T]), cs.Q)
        row[f"sel_{name}|fdp"] = float((~good[sel]).mean()) if sel.any() else 0.0
        row[f"sel_{name}|power"] = float((sel & good).sum() / max(good.sum(), 1))
    return row


def main(reps=5):
    d = cd.load("k562_gwps")
    g = np.isfinite(d.df["x_rho_k562"].to_numpy(float))
    rng = np.random.default_rng(20261207)
    rows = []
    n = len(d.df)
    for rep in range(reps):
        perm = rng.permutation(n)
        T, rest = np.sort(perm[:N_T]), perm[N_T:]
        for nB in GRID_B:
            B = np.sort(rest[:nB])
            for nP in GRID_P:
                P = np.sort(rest[nB:nB + nP])
                rows.append(dict(rep=rep, **one(d, g, P, B, T, rng)))
                print(f"rep {rep} n_B {nB} n_P {nP} 完成", flush=True)
        pd.DataFrame(rows).to_csv(pr.OUT / "pilot_scaling.csv", index=False)
    t = pd.DataFrame(rows)
    cols = [c for c in t.columns if c not in ("rep", "n_P", "n_B")]
    m = t.groupby(["n_B", "n_P"])[cols].mean()
    se = t.groupby(["n_B", "n_P"])[cols].sem()
    lines = [f"K562 全基因组试点规模（T = {N_T}，{reps} 次重复；± 为重复间标准误）"]
    show = ["r_med", "rho_spearman", "SCP|low", "NCP-nocell|low", "Mond-prior|low", "NCP-nocell|prior", "Mond-prior|prior",
            "SCP|cov", "Mond-prior|cov", "NCP-nocell|info", "Mond-prior|info",
            "sel_model|power", "sel_nocell|power", "sel_nocell|fdp"]
    for nB in GRID_B:
        lines.append(f"\n### n_B = {nB}\n{'n_P':>6}" + "".join(f"{c:>18}" for c in show))
        for nP in GRID_P:
            lines.append(f"{nP:>6}" + "".join(f"{m.loc[(nB, nP), c]:>11.3f}±{se.loc[(nB, nP), c]:<6.3f}" for c in show))
    txt = "\n".join(lines)
    print(txt)
    (pr.OUT / "pilot_scaling.txt").write_text(txt + "\n")


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 5)
