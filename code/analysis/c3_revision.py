"""
c3_revision.py —— 审稿意见（第一轮）要求的补充分析，6 个 CRISPRi 筛选，线性模型与均值基线。

每次划分（与 c3_bounds 相同的 split；random 与 tilt_rho:1.2 各 REPS 次）计算：
  S2  选择目标（R1-M2、R2-M2、R3-M6）：μ̂ 用严格前瞻先验（nocell：不含目标筛选自己的细胞数）或只用模型侧信号拟合，
      保形选择 + BH（FDR ≤ 0.2），阈值 = 训练池 P 上该目标的中位数
        r        线性模型 r（原主分析的目标）
        r_mean   均值基线的 r（同一选择程序用在不区分扰动的模型上）
        rc       线性模型中心化 r_c（预测与观测都减去训练平均响应）
        beat     r_线性 − r_均值（同一扰动上线性模型比均值基线好多少）
        dis      去衰减准确度 r / √max(ρ̂, 0.05)
        h0→h1    目标用第 0 半细胞定义（r 对 H0），选中集合在第 1 半细胞（独立测量）上评估
      并报告：线性与均值选中集合的 Jaccard；线性（目标 r）选中的预测中 r_c > 0、beat > 0 的比例
  S4  先验消融（R2-M1、R3-M2）：误差尺度只用 信度类 / 效应类 / 误差类 / 他筛选细胞数 / 全部（均为 nocell）先验，
      报告低信度组覆盖、有信息比例、AUGRC，以及预测 ρ̂ 与预测误差的相关
  R1-M7  AUGRC 的强 oracle：直接按实测 ρ̂ 排序
  R1-M5  tilt_rho 下：已知倾斜权重的加权保形（oracle WCP，nocell 尺度）与其有效样本量
输出：results/c3/revision/<ds>_<kind>.csv（每次划分每个指标一行，便于算蒙特卡洛误差）与 <ds>.txt 汇总
运行：.venv/bin/python -I -B code/analysis/c3_revision.py <ds> [reps=30] [kinds=random,tilt_rho:1.2]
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
import k562_phase3_minimal as p3  # noqa: E402
import c3_bounds as _c3b  # noqa: E402,F401
pc = _c3b.pc

warnings.filterwarnings("ignore")
ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "c3" / "revision"
Q = cs.Q


def predictions(d, P, others, model, seed):
    """P 上 5 折交叉拟合的样本外预测与 others 上用全部 P 的预测；返回 pred 与对应的训练平均响应 mu（逐行）。"""
    n, G = d.D.shape
    pred, mu = np.full((n, G), np.nan), np.full((n, G), np.nan)
    gi = d.df.gene_idx.to_numpy()

    def fit(tr, q):
        m = d.D[tr].mean(0)
        if model == "linear":
            Gm, W, b = p3.fit_linear(d.D[tr], gi[tr], d.baseline)
            return (Gm @ W @ Gm[gi[q]].T).T + b, m
        return np.tile(m, (len(q), 1)), m

    pred[others], m = fit(P, others)
    mu[others] = m
    fold = np.random.default_rng(seed).permutation(len(P)) % 5  # 与 cd.model_features 相同的折
    for f in range(5):
        tr, te = P[fold != f], P[fold == f]
        pred[te], m = fit(tr, te)
        mu[te] = m
    return pred, mu


def select(mu_hat, y, P, B, T, thr=None, y_eval=None, thr_eval=None):
    c = float(np.median(y[P])) if thr is None else thr
    sel = cs.bh(cs.conformal_p(mu_hat[B], y[B] <= c, mu_hat[T]), Q)
    ye = y if y_eval is None else y_eval
    ce = c if thr_eval is None else thr_eval
    good = ye[T] > ce
    return sel, dict(fdp=(~good[sel]).mean() if sel.any() else 0.0, power=(sel & good).sum() / max(good.sum(), 1),
                     n_sel=int(sel.sum()))


def run_one(rng, d, kind, seed):
    P, B, T = c3.split(rng, d.df, kind)
    others = np.r_[B, T]
    df = d.df
    lin = cd.model_features(d, P, others, "linear", seed)
    F = {c: df[c].to_numpy(dtype=float) for c in ["rho", "log_cells", "basal", "go_n", "log_eff", *d.xcols]}
    F.update({c: lin[c].to_numpy(dtype=float) for c in lin.columns})
    pl, mul = predictions(d, P, others, "linear", seed)
    pm, _ = predictions(d, P, others, "mean", seed)
    idx = np.r_[P, others]
    Y = {k: np.full(len(df), np.nan) for k in ["r", "r_mean", "rc", "beat", "dis", "r_h0", "r_h1"]}
    m = d.mask[idx]
    Y["r"][idx] = p3.rowcorr(pl[idx], d.D[idx], m)
    Y["r_mean"][idx] = p3.rowcorr(pm[idx], d.D[idx], m)
    Y["rc"][idx] = p3.rowcorr(pl[idx] - mul[idx], d.D[idx] - mul[idx], m)
    Y["beat"] = Y["r"] - Y["r_mean"]
    Y["dis"] = Y["r"] / np.sqrt(np.maximum(F["rho"], 0.05))
    Y["r_h0"][idx] = p3.rowcorr(pl[idx], d.H0[idx], m)
    Y["r_h1"][idx] = p3.rowcorr(pl[idx], d.H1[idx], m)
    X = lambda cols: np.column_stack([F[c] for c in cols])  # noqa: E731
    cf = lambda Xm, y, **kw: c3.crossfit_on_P(Xm, y, P, others, **kw)  # noqa: E731
    xl, nocell = c3.xline_f(d.xcols)
    MF = c3.MODEL_F
    rows = []

    def add(group, name, **kv):
        rows.append(dict(kind=kind, rep=seed, group=group, name=name, **kv))

    # ---- S2：选择目标 ----
    feats = {"model": MF, "nocell": MF + nocell}
    sets = {}
    for fname, cols in feats.items():
        for tgt in ["r", "rc", "beat", "dis"]:
            sel, res = select(cf(X(cols), Y[tgt]), Y[tgt], P, B, T)
            sets[(fname, tgt)] = sel
            add("select", f"{fname}|{tgt}", **res)
        # 均值基线：μ̂ 的模型侧特征用均值模型自己的（nn 对均值模型无意义，只用先验）
        cols_m = [c for c in cols if c not in MF] or ["basal"]
        sel, res = select(cf(X(cols_m), Y["r_mean"]), Y["r_mean"], P, B, T)
        sets[(fname, "r_mean")] = sel
        add("select", f"{fname}|r_mean", **res)
        # 独立一半：目标用 H0 定义与校准，评估用 H1
        mu0 = cf(X(cols), Y["r_h0"])
        sel, res = select(mu0, Y["r_h0"], P, B, T, y_eval=Y["r_h1"], thr_eval=float(np.median(Y["r_h1"][P])))
        add("select", f"{fname}|h0->h1", **res)
        _, res = select(mu0, Y["r_h0"], P, B, T)
        add("select", f"{fname}|h0->h0", **res)
        a, b = sets[(fname, "r")], sets[(fname, "r_mean")]
        add("overlap", f"{fname}|jaccard_lin_mean", value=(a & b).sum() / max((a | b).sum(), 1))
        if a.any():
            add("overlap", f"{fname}|lin_sel_rc_pos", value=float(np.mean(Y["rc"][T][a] > 0)))
            add("overlap", f"{fname}|lin_sel_beat_pos", value=float(np.mean(Y["beat"][T][a] > 0)))
        add("overlap", f"{fname}|all_T_beat_pos", value=float(np.mean(Y["beat"][T] > 0)))

    # ---- S4：先验消融（误差 e = 1 − r，nocell）----
    e = F["e"]
    base = ["basal", "go_n"]
    rel = ["go_rho", "emb_rho"] + [c for c in d.xcols if c.startswith("x_rho_")]
    eff = ["go_eff"] + [c for c in d.xcols if c.startswith("x_eff_")]
    err = [c for c in d.xcols if c.startswith("x_err_")]
    cel = [c for c in d.xcols if c.startswith("x_cells_")]
    abl = {"model": [], "design": base, "rel": base + rel, "eff": base + eff, "err": base + err, "cells_other": base + cel,
           "no_err": base + rel + eff + cel, "all": [c for c in nocell]}
    rb = np.digitize(F["rho"][T], np.quantile(df.rho, [1 / 3, 2 / 3]))
    for name, cols in abl.items():
        if cols:
            rt = cf(X(cols), F["rho"])
            F["_rt"] = rt
            sc_cols = ["_rt"] + MF + cols
        else:
            rt = np.full(len(df), np.nan)
            sc_cols = MF
        logs = cf(X(sc_cols), np.log(e + 1e-6))
        s = np.exp(logs)
        u = s[T] * c3.scp_q(e[B] / s[B])
        cov = e[T] <= u
        add("ablation", name, cov=cov.mean(), cov_t0=cov[rb == 0].mean(), info=np.mean(u < 0.8),
            augrc=p3.augrc(-u, e[T]),
            r_rho=np.corrcoef(rt[T], F["rho"][T])[0, 1] if cols else np.nan,
            r_err=np.corrcoef(logs[T], np.log(e[T] + 1e-6))[0, 1])
        _, res = select(cf(X(sc_cols), Y["r"]), Y["r"], P, B, T)
        add("ablation_select", name, **res)
        if name in ("model", "all"):  # 审稿意见 R2-M3：有 / 无跨细胞系先验的测试扰动分开报告
            xr = [c for c in d.xcols if c.startswith("x_rho_")]
            has = np.isfinite(np.column_stack([F[c] for c in xr])[T]).any(1)
            for flag in (True, False):
                if (has == flag).any():
                    add("prior_avail", f"{name}|{'有先验' if flag else '无先验'}", cov=cov[has == flag].mean(),
                        info=np.mean(u[has == flag] < 0.8), n=int((has == flag).sum()))

    # ---- R1-M7：AUGRC 参照 ----
    add("augrc_ref", "rank_by_measured_rho", augrc=p3.augrc(F["rho"][T], e[T]))
    add("augrc_ref", "random", augrc=float(np.mean(e[T]) * (len(T) + 1) / (2 * len(T))))  # 随机排序的期望 AUGRC

    # ---- R1-M5：tilt_rho 下已知倾斜权重的 oracle WCP ----
    if kind.startswith("tilt_rho"):
        lam = float(kind.split(":")[1]) if ":" in kind else 1.2
        z = (df.rho.to_numpy() - df.rho.mean()) / df.rho.std()
        w = np.exp(-1.5 * lam * z)  # 测试 / 校准 抽样密度比（相差一个常数）
        rt = cf(X(nocell), F["rho"])
        F["_rt"] = rt
        s = np.exp(cf(X(["_rt"] + MF + nocell), np.log(e + 1e-6)))
        wB, wT = w[B], w[T]
        u = pc.weighted_conformal_upper(e[B] / s[B], wB, wT, s[T], alpha=c3.ALPHA)
        cov = e[T] <= u
        add("tilt_oracle_wcp", "oracle_wcp_nocell", cov=cov.mean(), cov_t0=cov[rb == 0].mean(),
            info=np.mean(u < 0.8), inf=float(np.mean(~np.isfinite(u))), ess=wB.sum() ** 2 / (wB ** 2).sum())
        r = w[np.r_[B, T]]
        add("tilt_ratio", "density_ratio", p01=float(np.quantile(r, 0.01)), p99=float(np.quantile(r, 0.99)),
            ratio_99_01=float(np.quantile(r, 0.99) / np.quantile(r, 0.01)), ratio_max_min=float(r.max() / r.min()))
    return rows


def summarize(ds, rows):
    t = pd.DataFrame(rows)
    lines = [f"数据集 {ds}（线性模型；均值基线；严格前瞻先验 nocell）"]
    for kind, g in t.groupby("kind", sort=False):
        n = g.rep.nunique()
        lines.append(f"\n### {kind}（{n} 次划分；± 为蒙特卡洛标准误）")
        se = lambda x: x.std(ddof=1) / np.sqrt(len(x))  # noqa: E731
        s = g[g.group == "select"]
        lines.append("选择（FDR ≤ 0.2）：目标 | 平均 FDP | 功效 | 选中数")
        for name, h in s.groupby("name", sort=False):
            lines.append(f"  {name:<20} {h.fdp.mean():.3f} ± {se(h.fdp):.3f} | {h.power.mean():.3f} ± {se(h.power):.3f} | {h.n_sel.mean():.1f}")
        o = g[g.group == "overlap"]
        lines.append("重叠：" + "；".join(f"{k} {h.value.mean():.2f}" for k, h in o.groupby("name", sort=False)))
        a = g[g.group == "ablation"]
        lines.append("先验消融（nocell）：先验 | 合并覆盖 | 低信度组 | 有信息 | AUGRC | r(ρ̃, ρ̂) | r(预测 log e, log e)")
        for name, h in a.groupby("name", sort=False):
            lines.append(f"  {name:<12} {h["cov"].mean():.3f} | {h.cov_t0.mean():.3f} ± {se(h.cov_t0):.3f} | {h['info'].mean():.2f} | "
                         f"{h.augrc.mean():.3f} | {h.r_rho.mean():.2f} | {h.r_err.mean():.2f}")
        a = g[g.group == "ablation_select"]
        lines.append("  消融后选择功效（目标 r）：" + "；".join(f"{k} {h.power.mean():.2f}（FDP {h.fdp.mean():.2f}）"
                                                    for k, h in a.groupby("name", sort=False)))
        pa_ = g[g.group == "prior_avail"]
        if len(pa_):
            lines.append("有 / 无跨细胞系先验：" + "；".join(f"{k} 覆盖 {h['cov'].mean():.3f}、有信息 {h['info'].mean():.2f}（每次约 {h.n.mean():.0f} 个）"
                                               for k, h in pa_.groupby("name", sort=False)))
        r = g[g.group == "augrc_ref"]
        lines.append("AUGRC 参照：" + "；".join(f"{k} {h.augrc.mean():.3f}" for k, h in r.groupby("name", sort=False)))
        w = g[g.group == "tilt_oracle_wcp"]
        if len(w):
            lines.append(f"已知权重 oracle WCP（nocell）：合并覆盖 {w["cov"].mean():.3f}，低信度组 {w.cov_t0.mean():.3f}，有信息 {w['info'].mean():.2f}，"
                         f"∞ 比例 {w['inf'].mean():.2f}，ESS 中位 {w.ess.median():.0f} / {c3.N_B}")
            d = g[g.group == "tilt_ratio"]
            lines.append(f"测试 / 校准密度比：1–99 分位 {d.p01.median():.3g}–{d.p99.median():.3g}（比值 {d.ratio_99_01.median():.0f}），"
                         f"最大 / 最小 {d.ratio_max_min.median():.0f}")
    return "\n".join(lines)


def main(ds="k562", reps=30, kinds="random,tilt_rho:1.2"):
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(20261203)
    rows = []
    if reps == 0:  # 只用已有的逐次划分 CSV 重新汇总
        for kind in kinds.split(","):
            rows += pd.read_csv(OUT / f"{ds}_{kind.replace(':', '')}.csv").to_dict("records")
        txt = summarize(ds, rows)
        print(txt)
        (OUT / f"{ds}.txt").write_text(txt + "\n")
        return
    d = cd.load(ds)
    for kind in kinds.split(","):
        part = []
        for i in range(reps):
            part += run_one(rng, d, kind, i)
        pd.DataFrame(part).to_csv(OUT / f"{ds}_{kind.replace(':', '')}.csv", index=False)
        rows += part
        print(f"{kind} 完成", flush=True)
    txt = summarize(ds, rows)
    print(txt)
    (OUT / f"{ds}.txt").write_text(txt + "\n")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "k562", int(sys.argv[2]) if len(sys.argv) > 2 else 30,
         sys.argv[3] if len(sys.argv) > 3 else "random,tilt_rho:1.2")
