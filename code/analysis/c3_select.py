"""
c3_select.py —— C3 的弃答部分：有 FDR 保证地挑出"可以相信的预测"（保形选择，Jin & Candès 2023, JMLR）

问题：在没有测量的扰动里，挑出哪些模型预测足够好（r > C_GOOD），并保证被挑中的里面"差预测"的比例（FDR）≤ Q。
做法：μ̂(x) = 用特征预测 r 的回归（在 P 上拟合）。校准集 B 中 r ≤ C_GOOD 的扰动是"零假设"。
  保形 p 值 p_j = (1 + #{i ∈ B：r_i ≤ C_GOOD 且 μ̂(X_i) ≥ μ̂(X_j)}) / (|B| + 1)，再对测试集做 BH（水平 Q）。
  移位时用加权版本（Jin & Candès 2023b，权重同 WCP：逻辑回归区分 P 与 T1，截断 99% 分位）。
μ̂ 的特征：model（模型侧）/ prior（模型侧 + 设计 + 先验）/ xline（再加 RPE1 跨细胞系先验）/ oracle（再加实测 ρ̂，回顾参照）
对照：plugin = 直接选 μ̂ > C_GOOD（没有保证）
阈值：abs = 固定 r > 0.3；rel = 训练池 P 中（交叉拟合）r 的中位数，按细胞系 / 每次划分自适应（不看 B、T）
Γ-稳健（robΓ，只对 xline）：p^Γ = Γ(1 + N) / (Γ(1 + N) + |B| − N)，N = 预测分数不低于测试点的零假设校准点数；
  对应测试分布相对校准分布的似然比在 [1/Γ, Γ] 内未知时的最坏情形（Jin, Ren & Candès 2023 的边际敏感性模型）
深度匹配（只在 half_depth 下）：dmconf = 校准集 B 也用半深度测量（r、细胞数按半深度），与测试集可交换
评估（在 T2 上）：实际 FDP、功效（选中的好预测 / 全部好预测）、选中数
运行：.venv/bin/python -I -B code/analysis/c3_select.py [linear|mean] [重复次数] [移位列表，逗号分隔] [数据集] [abs|rel]
"""
import pathlib
import sys
import warnings

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import c3_data as cd  # noqa: E402
import c3_bounds as c3  # noqa: E402

warnings.filterwarnings("ignore")
C_GOOD, Q = 0.3, 0.2
def feats(xcols):
    xl, nc = c3.xline_f(xcols)
    return {"model": c3.MODEL_F, "prior": c3.MODEL_F + c3.PRIOR_F, "xline": c3.MODEL_F + xl, "nocell": c3.MODEL_F + nc,
            "oracle": c3.MODEL_F + xl + ["rho"]}


def bh(p, q):
    """Benjamini–Hochberg：返回被拒绝（= 被选中）的布尔数组。"""
    m = len(p)
    order = np.argsort(p)
    ok = np.where(p[order] <= q * np.arange(1, m + 1) / m)[0]
    sel = np.zeros(m, bool)
    if len(ok):
        sel[order[: ok.max() + 1]] = True
    return sel


def conformal_p(mu_B, null_B, mu_T, wB=None, wT=None):
    """（加权）保形 p 值：零假设校准点中预测分数不低于测试点的（加权）比例。"""
    if wB is None:
        wB, wT = np.ones(len(mu_B)), np.ones(len(mu_T))
    num = np.array([wt + np.sum(wB * (null_B & (mu_B >= m))) for m, wt in zip(mu_T, wT)])
    return num / (wB.sum() + wT)


def run_one(rng, d, model, kind, fam=None, seed=0, thr="abs"):
    P, B, T = c3.split(rng, d.df, kind, fam)
    half = np.r_[np.zeros(len(B), bool), np.full(len(T), kind == "half_depth")]
    mf = cd.model_features(d, P, np.r_[B, T], model, seed, half)
    F = {c: d.df[c].to_numpy(dtype=float, copy=True) for c in ["rho", "log_cells", "basal", "go_n", *d.xcols]}
    FEATS = feats(d.xcols)
    if kind == "half_depth":
        F["log_cells"][T] = d.df.log_cells_half.to_numpy()[T]
        F["rho"][T] = d.df.rho_half.to_numpy()[T]
    F.update({c: mf[c].to_numpy(dtype=float) for c in mf.columns})
    others = np.r_[B, T]
    X = lambda cols: np.column_stack([F[c] for c in cols])  # noqa: E731
    r = 1 - F["e"]
    c_good = C_GOOD if thr == "abs" else float(np.median(r[P]))
    perm = rng.permutation(len(T))
    T1, T2 = T[perm[: len(T) // 2]], T[perm[len(T) // 2:]]
    good = r[T2] > c_good
    # 权重（只在移位划分时用；随机划分时权重约为 1）
    Xw = X(FEATS["xline"])
    Xw = np.where(np.isnan(Xw), np.nanmedian(Xw[P], axis=0), Xw)  # RPE1 缺失值用 P 的中位数填（逻辑回归不接受 NaN）
    clf = make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=2000))
    clf.fit(np.vstack([Xw[P], Xw[T1]]), np.r_[np.zeros(len(P)), np.ones(len(T1))])

    def w(rows):
        p = np.clip(clf.predict_proba(Xw[rows])[:, 1], 1e-4, 1 - 1e-4)
        return p / (1 - p)
    wB, wT = w(B), w(T2)
    cap = np.quantile(np.r_[wB, wT], 0.99)
    wB, wT = np.minimum(wB, cap), np.minimum(wT, cap)
    res = {}
    for name, cols in FEATS.items():
        mu = c3.crossfit_on_P(X(cols), r, P, others)
        null_B = r[B] <= c_good
        for tag, sel in [("plugin", mu[T2] > c_good),
                         ("conf", bh(conformal_p(mu[B], null_B, mu[T2]), Q)),
                         ("wconf", bh(conformal_p(mu[B], null_B, mu[T2], wB, wT), Q))]:
            n_sel = sel.sum()
            res[f"{name}-{tag}"] = dict(n_sel=n_sel, fdp=(~good[sel]).mean() if n_sel else 0.0,
                                        power=(sel & good).sum() / max(good.sum(), 1))
        if name in ("xline", "nocell"):
            N = np.array([np.sum(null_B & (mu[B] >= m)) for m in mu[T2]])
            for g in (2, 3):
                pg = g * (1 + N) / (g * (1 + N) + len(B) - N)
                sel = bh(pg, Q)
                n_sel = sel.sum()
                res[f"{name}-rob{g}"] = dict(n_sel=n_sel, fdp=(~good[sel]).mean() if n_sel else 0.0,
                                             power=(sel & good).sum() / max(good.sum(), 1))
        if kind == "half_depth":  # 深度匹配：B 的特征与 r 都换成半深度，再算一次 μ̂(B)
            G = dict(F)
            G["log_cells"] = F["log_cells"].copy()
            G["log_cells"][B] = d.df.log_cells_half.to_numpy()[B]
            XB = np.column_stack([G[c] for c in cols])
            mu_dm = c3.crossfit_on_P(XB, r, P, others)
            r_dm = 1 - F["e_half"][B]
            sel = bh(conformal_p(mu_dm[B], r_dm <= c_good, mu[T2]), Q)
            n_sel = sel.sum()
            res[f"{name}-dmconf"] = dict(n_sel=n_sel, fdp=(~good[sel]).mean() if n_sel else 0.0,
                                         power=(sel & good).sum() / max(good.sum(), 1))
    res["_n_good"] = good.sum()
    res["_c_good"] = c_good
    return res


def report(kind, res):
    print(f"\n### 移位 = {kind}（{len(res)} 次；好预测阈值中位 {np.median([x['_c_good'] for x in res]):.2f}；"
          f"T2 中好预测平均 {np.mean([x['_n_good'] for x in res]):.1f} 个）")
    print(f"{'μ̂ 特征 - 选择方法':<20}{'平均 FDP':>10}{'P(FDP>Q)':>10}{'功效':>8}{'选中数':>8}{'FDP 标准误':>12}{'功效标准误':>12}")
    for k in [k for k in res[0] if not k.startswith("_")]:
        v = {m: np.array([x[k][m] for x in res], float) for m in res[0][k]}
        se = lambda a: a.std(ddof=1) / np.sqrt(len(a))  # noqa: E731  蒙特卡洛标准误（划分间）
        print(f"{k:<20}{v['fdp'].mean():>10.3f}{(v['fdp'] > Q).mean():>10.2f}{v['power'].mean():>8.3f}{v['n_sel'].mean():>8.1f}"
              f"{se(v['fdp']):>12.3f}{se(v['power']):>12.3f}")


def main(model="linear", reps=30, kinds="random,half_depth,tilt_rho,tilt_study,family", dataset="k562", thr="abs"):
    d = cd.load(dataset)
    print(f"数据集 {dataset}；模型 {model}；好预测 = r > {C_GOOD if thr == 'abs' else '训练池 r 中位数'}；目标 FDR ≤ {Q}（conf = 保形选择 + BH；wconf = 加权；plugin = 无保证）")
    rng = np.random.default_rng(20261125)
    kinds = kinds.split(",")
    for kind in [k for k in kinds if k != "family"]:
        report(kind, [run_one(rng, d, model, kind, seed=i, thr=thr) for i in range(reps)])
    if "family" not in kinds:
        return
    fams = c3.pick_families(d.go)
    report("family", [run_one(rng, d, model, "family", v, seed=i, thr=thr) for i, (_, v) in enumerate(fams)])


if __name__ == "__main__":
    main(*([sys.argv[1]] if len(sys.argv) > 1 else []), *([int(sys.argv[2])] if len(sys.argv) > 2 else []),
         *([sys.argv[3]] if len(sys.argv) > 3 else []), *([sys.argv[4]] if len(sys.argv) > 4 else []),
         *([sys.argv[5]] if len(sys.argv) > 5 else []))
