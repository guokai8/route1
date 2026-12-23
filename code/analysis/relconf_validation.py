"""
reproduce_paper.py —— 用 relconf 复现论文中的数字（在本仓库的分析代码之外独立实现，检查一致性）

1. 伪扰动检验：K562 / HEK293T（批次匹配）/ Zhu T 细胞 D1 静息 —— 与 results/c1/diagnostics.txt 对比
2. 信度感知保形：K562 随机划分（与 c3_bounds 相同的划分、模型、特征），低信度三分之一覆盖：SCP 0.767、NCP-xline 0.889
3. 保形选择：同一划分上 xline-conf 的功效与 FDR（论文：K562 功效 0.84 附近，FDR ≈ 0.2）
运行（在 route1/ 下）：software/relconf/.venv/bin/python code/analysis/relconf_validation.py [重复次数，默认 30]
"""
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code" / "analysis"))
sys.path.insert(0, str(ROOT / "code"))
import c3_bounds as c3  # noqa: E402  只借用数据加载、划分与模型拟合（与论文相同的输入）
import c3_data as cd  # noqa: E402
import c1_diagnostics as c1  # noqa: E402

import relconf as rc  # noqa: E402


def part1():
    print("== 1. 伪扰动检验（relconf.pseudo_perturbation_test 对 c1_diagnostics.diagnose）")
    for name, f in [s for s in c1.SCREENS if s[0] in ("K562 (Replogle)", "HEK293T (X-Atlas)", "CD4+ T D1 (Zhu)")]:
        S, N, is_ntc = f()
        a = rc.pseudo_perturbation_test(S, N, is_ntc)
        b = c1.diagnose(S, N, is_ntc)
        same = np.allclose([a.median, a.frac_ge_05, a.dose_response, a.axis_share, a.median_after_ntc],
                           [b["rh_med"], b["rh_05"], b["dose"], b["pc1"], b["rh_c_med"]])
        print(f"  {name:<20} 中位 {a.median:.3f}  ≥0.5 {a.frac_ge_05:.1%}  剂量 {a.dose_response:+.2f}  "
              f"主轴 {a.axis_share:.3f}  回归后 {a.median_after_ntc:.3f}  → {a.verdict()}  | 与论文代码一致：{same}")


def part2_3(reps):
    print(f"\n== 2–3. K562 随机划分 {reps} 次（同一随机数种子与划分）")
    d = cd.load("k562")
    rng = np.random.default_rng(0)
    cov_scp, cov_x, info_x, fdp, power = [], [], [], [], []
    for rep in range(reps):
        P, B, T = c3.split(rng, d.df, "random")
        mf = cd.model_features(d, P, np.r_[B, T], "linear", rep)
        F = {c: d.df[c].to_numpy(dtype=float) for c in ["rho", "log_cells", "basal", "go_n", *d.xcols]}
        F.update({c: mf[c].to_numpy(dtype=float) for c in mf.columns})
        e = F["e"]
        others = np.r_[B, T]
        xl, _ = c3.xline_f(d.xcols)
        X = lambda cols: np.column_stack([F[c] for c in cols])  # noqa: E731
        # 信度先验：与论文相同的交叉拟合；尺度特征 = ρ̃ + 模型侧 + 先验
        F["rho_t"] = rc.crossfit_predict(X(xl), F["rho"], P, others)
        Xs = X(["rho_t"] + c3.MODEL_F + xl)
        # relconf 的 fit 用全部 P 拟合尺度（论文对 P 自身用交叉拟合，只影响 P 上的值，不影响 B / T）
        model = rc.ReliabilityConformal(alpha=0.1).fit(Xs[P], e[P]).calibrate(Xs[B], e[B])
        up = model.upper(Xs[T])
        q_scp = rc.conformal_quantile(e[B], 0.1)
        edges = np.quantile(F["rho"], [1 / 3, 2 / 3])  # 全体固定档界（与 c3_bounds.report 相同）
        low = F["rho"][T] <= edges[0]
        perm = rng.permutation(len(T))
        T2 = perm[len(T) // 2:]  # 评估在 T 的一半上（与论文相同）
        cov_scp.append(np.mean((e[T] <= q_scp)[T2][low[T2]]))
        cov_x.append(np.mean((e[T] <= up)[T2][low[T2]]))
        info_x.append(np.mean(up[T2] < 0.8))
        # 选择：预测准确度 = 交叉拟合的 GBM（特征同上）；阈值 = P 的交叉拟合 r 中位
        r = 1 - e
        mu = rc.crossfit_predict(X(c3.MODEL_F + xl), r, P, others)
        thr = float(np.median(r[P]))
        T2i = T[T2]
        sel = rc.conformal_select(mu[B], r[B], mu[T2i], threshold=thr, fdr=0.2)
        good = r[T2i] > thr
        fdp.append((~good[sel]).mean() if sel.any() else 0.0)
        power.append((sel & good).sum() / max(good.sum(), 1))
    print(f"  低信度三分之一覆盖：SCP {np.mean(cov_scp):.3f}（论文 0.767），relconf NCP-xline {np.mean(cov_x):.3f}（论文 0.889）")
    print(f"  有信息上界比例 {np.mean(info_x):.2f}（论文 0.28）")
    print(f"  保形选择：FDR {np.mean(fdp):.3f}，功效 {np.mean(power):.3f}（论文：K562 xline-conf，相对阈值）")


if __name__ == "__main__":
    part1()
    part2_3(int(sys.argv[1]) if len(sys.argv) > 1 else 30)
