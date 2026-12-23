"""
c3_gamma_transfer.py —— 第 6 项：用数据确定 Γ —— 把一个筛选上的保形校准直接用到另一个筛选时，需要多大的 Γ 才能恢复覆盖

做法（不重新训练模型；用各筛选 5 折交叉拟合的线性模型误差 e = 1 − r_linear）：
  特征（测量前就有、各筛选对齐）：log 细胞数、靶基因基线表达、log(1 + GO 注释数)、模型侧 nn / norm / emb，
    以及跨细胞系先验在各来源上的平均（x_rho、x_eff、x_cells、x_err）
  对每个有序对 A → B：A 随机对半，A1 上用梯度提升拟合 σ(x)（回归 log e），A2 上算归一化分数 e/σ 的分位数；
    在 B 的全部靶基因上评估覆盖（边际、按 B 实测信度三档的最低档）。Γ* = 使边际覆盖 ≥ 0.90 的最小 Γ（Γ 网格 1–50）。
  对照：A → A（A 内三分：拟合 / 校准 / 测试），应得 Γ* ≈ 1。各 20 次随机划分。
  另报告"只修正全局水平"的版本：用 B 的 20 个靶基因（随机抽）重新估计分位数（少量本筛选校准数据）时的覆盖。
运行：.venv/bin/python -I -B code/analysis/c3_gamma_transfer.py > results/c3/gamma_transfer.txt
"""
import pathlib
import sys
import warnings

import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingRegressor

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import c3_bounds as cb  # noqa: E402
import c3_data as cd  # noqa: E402

warnings.filterwarnings("ignore")
ALPHA, REPS, N_SMALL = 0.1, 20, 20
GAMMAS = [1, 1.25, 1.5, 2, 2.5, 3, 4, 5, 7, 10, 15, 20, 30, 50]
SCREENS = ["k562", "rpe1", "hepg2", "jurkat", "hct116", "hek293t"]
FEAT = ["log_cells", "basal", "go_n", "nn", "norm", "emb", "x_rho", "x_eff", "x_cells", "x_err"]


def frame(name):
    d = cd.load(name)
    pt = pd.read_csv(cd.PHASE3[name] / "per_target.csv").set_index("target")
    df = d.df.set_index("target")
    out = pd.DataFrame(index=df.index)
    out["e"] = 1 - pt.r_linear.reindex(df.index)
    out["nn"], out["norm"], out["emb"] = pt.nn_linear.reindex(df.index), pt.norm_linear.reindex(df.index), pt.emb.reindex(df.index)
    for c in ["log_cells", "basal", "go_n", "rho"]:
        out[c] = df[c]
    for k in ["rho", "eff", "cells", "err"]:
        out[f"x_{k}"] = df[[c for c in d.xcols if c.startswith(f"x_{k}_")]].mean(axis=1)
    return out.dropna(subset=["e", "rho"])


def gbm():
    return HistGradientBoostingRegressor(max_iter=200, max_depth=3, learning_rate=0.05, random_state=0)


def cover(sB, eB, q):
    return np.mean(eB <= sB * q)


def main():
    fr = {s: frame(s) for s in SCREENS}
    rng = np.random.default_rng(20261128)
    rows = []
    for a in SCREENS:
        A = fr[a]
        for b in SCREENS:
            B = fr[b]
            for rep in range(REPS):
                idx = rng.permutation(len(A))
                if a == b:  # 同一筛选：三分
                    i1, i2, i3 = np.array_split(idx, 3)
                    fit, cal, test = A.iloc[i1], A.iloc[i2], A.iloc[i3]
                else:
                    i1, i2 = np.array_split(idx, 2)
                    fit, cal, test = A.iloc[i1], A.iloc[i2], B
                m = gbm().fit(fit[FEAT], np.log(fit.e + 1e-6))
                s_cal, s_test = np.exp(m.predict(cal[FEAT])), np.exp(m.predict(test[FEAT]))
                sc = cal.e.to_numpy() / s_cal
                low = test.rho.to_numpy() <= np.quantile(test.rho, 1 / 3)
                et = test.e.to_numpy()
                cov = {g: cover(s_test, et, cb.robust_q(sc, g) if g > 1 else cb.scp_q(sc)) for g in GAMMAS}
                g_star = next((g for g in GAMMAS if cov[g] >= 1 - ALPHA), np.inf)
                q1 = cb.scp_q(sc)
                # 少量本筛选校准：从测试筛选取 20 个靶基因重估分位数（a ≠ b 时），其余评估
                if a != b:
                    j = rng.choice(len(test), N_SMALL, replace=False)
                    rest = np.setdiff1d(np.arange(len(test)), j)
                    q_small = cb.scp_q(et[j] / s_test[j])
                    cov_small = np.mean(et[rest] <= s_test[rest] * q_small)
                else:
                    cov_small = np.nan
                rows.append(dict(cal=a, test=b, rep=rep, cov=cov[1], cov_low=np.mean(et[low] <= s_test[low] * q1),
                                 g_star=g_star, cov_g2=cov[2], cov_small=cov_small,
                                 med_e_cal=np.median(cal.e), med_e_test=np.median(et)))
        print(f"{a} 完成", file=sys.stderr)
    df = pd.DataFrame(rows)
    df.to_csv(pathlib.Path(cb.__file__).resolve().parents[2] / "results" / "c3" / "gamma_transfer.csv", index=False)
    g = df.groupby(["cal", "test"], sort=False).agg(cov=("cov", "mean"), cov_low=("cov_low", "mean"), cov_g2=("cov_g2", "mean"),
                                                   g_star=("g_star", "median"), cov_small=("cov_small", "mean"),
                                                   e_cal=("med_e_cal", "mean"), e_test=("med_e_test", "mean"))
    print(f"跨筛选校准（{REPS} 次随机划分；e = 1 − r，线性模型；目标覆盖 0.90）")
    print("cov = 直接迁移的边际覆盖；low = 测试筛选最低信度三分之一；Γ* = 使边际覆盖 ≥ 0.90 的最小 Γ（中位数）；"
          "cov(Γ=2)；small = 用测试筛选 20 个靶基因重估分位数后的覆盖；e 中位 = 校准 / 测试筛选的误差中位数")
    print(f"{'校准':<8}{'测试':<9}{'cov':>6}{'low':>6}{'Γ*':>6}{'Γ=2':>6}{'small':>7}{'e中位':>13}")
    for (a, b), r in g.iterrows():
        print(f"{a:<8}{b:<9}{r['cov']:>6.2f}{r.cov_low:>6.2f}{r.g_star:>6.3g}{r.cov_g2:>6.2f}"
              f"{(f'{r.cov_small:.2f}' if np.isfinite(r.cov_small) else '—'):>7}{r.e_cal:>7.2f}/{r.e_test:.2f}")
    off = df[df.cal != df.test]
    print(f"\n跨筛选（{off.groupby(['cal', 'test']).ngroups} 个有序对）：直接迁移的边际覆盖范围 "
          f"{g.loc[[k for k in g.index if k[0] != k[1]], 'cov'].min():.2f}–{g.loc[[k for k in g.index if k[0] != k[1]], 'cov'].max():.2f}；"
          f"Γ* 中位数的分布：{np.round(g.loc[[k for k in g.index if k[0] != k[1]], 'g_star'].quantile([.25, .5, .75]).to_numpy(), 2).tolist()}（25/50/75%）")


if __name__ == "__main__":
    main()
