"""
fdp_check.py —— 核查试点规模分析中保形选择的 FDP 略高于 0.2（pilot_scaling.txt：0.221 ± 0.011）。

pilot_scaling 中每次重复的 10 个格子共用同一测试集 T（与同一 B），格子之间不独立，按格子平均会把一次偏高的 T 计多次。
这里每次重复都重新抽 P、B、T（相互独立），只做选择（与 pilot_scaling.one 的选择部分相同），报告
  FDP 的均值与按重复的标准误、P(FDP > 0.2)、π0（T 中零假设比例，仅作参考）
网格：n_P ∈ {250, 4000}，n_B = 1000，n_T = 2000，REPS 次独立划分
运行：python -I -B code/analysis/fdp_check.py [REPS，默认 30]
输出：results/prospective/fdp_check.csv 与 fdp_check.txt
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
import prospective as pr  # noqa: E402

warnings.filterwarnings("ignore")
N_T, N_B = 2000, 1000
GRID_P = (250, 4000)


def one(d, P, B, T, seed):
    mf = cd.model_features(d, P, np.r_[B, T], "linear", seed)
    F = {c: d.df[c].to_numpy(dtype=float) for c in ["basal", "go_n", *d.xcols]}
    F.update({c: mf[c].to_numpy(dtype=float) for c in mf.columns})
    _, nocell = c3.xline_f(d.xcols)
    r = 1 - F["e"]
    thr = float(np.median(r[P]))
    good = r[T] > thr
    row = dict(n_P=len(P), pi0=float(np.mean(~good)))
    for name, cols in {"model": c3.MODEL_F, "nocell": c3.MODEL_F + nocell}.items():
        mu = c3.crossfit_on_P(np.column_stack([F[c] for c in cols]), r, P, np.r_[B, T])
        sel = cs.bh(cs.conformal_p(mu[B], r[B] <= thr, mu[T]), cs.Q)
        row[f"{name}|fdp"] = float((~good[sel]).mean()) if sel.any() else 0.0
        row[f"{name}|power"] = float((sel & good).sum() / max(good.sum(), 1))
        row[f"{name}|n_sel"] = int(sel.sum())
    return row


def main(reps=30):
    d = cd.load("k562_gwps")
    rng = np.random.default_rng(20261208)
    rows = []
    for rep in range(reps):
        for nP in GRID_P:
            perm = rng.permutation(len(d.df))  # 每个格子、每次重复独立抽取 P、B、T
            T, B, P = np.sort(perm[:N_T]), np.sort(perm[N_T:N_T + N_B]), np.sort(perm[N_T + N_B:N_T + N_B + nP])
            rows.append(dict(rep=rep, **one(d, P, B, T, int(rng.integers(1 << 30)))))
        print(f"rep {rep} 完成", flush=True)
        pd.DataFrame(rows).to_csv(pr.OUT / "fdp_check.csv", index=False)
    t = pd.DataFrame(rows)
    lines = [f"K562 全基因组，独立划分 {reps} 次 × 训练池 {GRID_P}；n_B = {N_B}，n_T = {N_T}；目标 FDR 0.2"]
    for nP, g in t.groupby("n_P"):
        lines.append(f"\n### n_P = {nP}：π0 均值 {g.pi0.mean():.3f}")
        for name in ("model", "nocell"):
            f = g[f"{name}|fdp"]
            lines.append(f"{name:<7} FDP {f.mean():.3f} ± {f.sem():.3f}（P(FDP > 0.2) = {(f > 0.2).mean():.2f}）  "
                         f"功效 {g[f'{name}|power'].mean():.3f}  选中 {g[f'{name}|n_sel'].mean():.0f}")
    txt = "\n".join(lines)
    print(txt)
    (pr.OUT / "fdp_check.txt").write_text(txt + "\n")


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 30)
