"""
de_recall.py —— 审稿意见 R3-M6：保形选择选中的预测在下游是否更有用。

下游量：每个扰动观测响应中绝对变化最大的 50 个基因（top-DE，去掉靶基因）；预测的 top-50 与之重叠的比例（DE 召回）
以及这 50 个基因上方向一致的比例。比较（与 c3_revision 相同的 30 次随机划分，线性模型，严格前瞻先验）：
  选中（目标 r）、选中（目标 r_c）、未选中、全部测试扰动，以及均值基线在同一扰动上的 DE 召回
输出：results/c3/revision/de_recall.txt
运行：.venv/bin/python -I -B code/analysis/de_recall.py [ds ...]
"""
import pathlib
import sys
import warnings

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import c3_bounds as c3  # noqa: E402
import c3_data as cd  # noqa: E402
import c3_revision as cr  # noqa: E402
import k562_phase3_minimal as p3  # noqa: E402

warnings.filterwarnings("ignore")
ROOT = pathlib.Path(__file__).resolve().parents[2]
K = 50


def de_metrics(pred, obs, mask):
    rec, sign = np.zeros(len(pred)), np.zeros(len(pred))
    for i in range(len(pred)):
        o, p = np.where(mask[i], obs[i], 0), np.where(mask[i], pred[i], 0)
        top_o = np.argsort(-np.abs(o))[:K]
        top_p = np.argsort(-np.abs(p))[:K]
        rec[i] = len(np.intersect1d(top_o, top_p)) / K
        sign[i] = np.mean(np.sign(p[top_o]) == np.sign(o[top_o]))
    return rec, sign


def main(dss):
    out = ["筛选 | 组 | DE 召回（top-50 重叠）线性 | 方向一致 线性 | DE 召回 均值基线 | n（每次划分平均）"]
    for ds in dss:
        d = cd.load(ds)
        rng = np.random.default_rng(20261204)
        acc = {}
        for rep in range(30):
            P, B, T = c3.split(rng, d.df, "random")
            others = np.r_[B, T]
            lin = cd.model_features(d, P, others, "linear", rep)
            F = {c: d.df[c].to_numpy(dtype=float) for c in ["rho", "log_cells", "basal", "go_n", "log_eff", *d.xcols]}
            F.update({c: lin[c].to_numpy(dtype=float) for c in lin.columns})
            pl, mul = cr.predictions(d, P, others, "linear", rep)
            pm, _ = cr.predictions(d, P, others, "mean", rep)
            idx = np.r_[P, others]
            m = d.mask[idx]
            r = np.full(len(d.df), np.nan)
            rc = np.full(len(d.df), np.nan)
            r[idx] = p3.rowcorr(pl[idx], d.D[idx], m)
            rc[idx] = p3.rowcorr(pl[idx] - mul[idx], d.D[idx] - mul[idx], m)
            X = lambda cols: np.column_stack([F[c] for c in cols])  # noqa: E731
            _, nocell = c3.xline_f(d.xcols)
            cols = c3.MODEL_F + nocell
            rec_l, sgn_l = de_metrics(pl[T], d.D[T], d.mask[T])
            rec_m, _ = de_metrics(pm[T], d.D[T], d.mask[T])
            groups = {"全部测试": np.ones(len(T), bool)}
            for tgt, y in [("r", r), ("r_c", rc)]:
                mu = c3.crossfit_on_P(X(cols), y, P, others)
                sel, _ = cr.select(mu, y, P, B, T)
                groups[f"选中（目标 {tgt}）"] = sel
                groups[f"未选中（目标 {tgt}）"] = ~sel
            for g, msk in groups.items():
                if msk.any():
                    acc.setdefault(g, []).append((rec_l[msk].mean(), sgn_l[msk].mean(), rec_m[msk].mean(), msk.sum()))
        for g, v in acc.items():
            v = np.array(v)
            out.append(f"{ds:<8}| {g:<14}| {v[:, 0].mean():.3f} | {v[:, 1].mean():.3f} | {v[:, 2].mean():.3f} | {v[:, 3].mean():.0f}")
        print("\n".join(out[-len(acc):]), flush=True)
    (ROOT / "results" / "c3" / "revision" / "de_recall.txt").write_text("\n".join(out) + "\n")


if __name__ == "__main__":
    main(sys.argv[1:] or ["k562", "rpe1", "hepg2", "jurkat", "hct116", "hek293t"])
