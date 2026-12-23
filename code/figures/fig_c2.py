"""
fig_c2.py —— 主图 C2：逐扰动准确度由测量信度主导；置信度"是否有效"取决于准确度指标

a  4 个细胞系：均值基线的 r 与实测信度 ρ̂（每点一个靶基因；Spearman）
b  线性模型各置信度的 ΔAUGRC = 随机排序的期望 AUGRC − AUGRC（越大越好；ρ̂ > 0.1 的靶基因）
c  GEARS：三个置信度与三种准确度指标的 Spearman，原始（空心）与扣除观测效应范数后（实心），95% bootstrap CI
d  GEARS 自带置信度与 r 的关系，颜色 = 细胞间方差增量（离散度）
数据：results/k562_phase3、results/phase3_*（per_target.csv）；results/gears_k562/{metric_ci.txt, unc_mechanism.csv}
运行：.venv/bin/python -I -B code/figures/fig_c2.py → results/figures/fig_c2.{svg,pdf,png}
"""
import pathlib
import re
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT / "code" / "analysis"))
import k562_phase3_minimal as p3  # noqa: E402
import style as st  # noqa: E402

P3 = {"k562": "k562_phase3", "rpe1": "phase3_rpe1", "hepg2": "phase3_hepg2", "jurkat": "phase3_jurkat"}
CONF = [("rho", "Measured reliability ρ̂ (oracle)", st.C["oracle"]), ("nn_linear", "−NN distance", st.C["ours"]),
        ("norm_linear", "Prediction norm", st.C["prior"]), ("emb", "−Embedding novelty", st.C["base"]),
        ("basal", "Target basal expression", st.C["base"]), ("n_cells", "Cell count", st.C["base_dark"])]


def panel_a(fig, gs):
    axes = []
    for j, ds in enumerate(st.LINES):
        ax = fig.add_subplot(gs[j])
        df = pd.read_csv(ROOT / "results" / P3[ds] / "per_target.csv")
        ax.scatter(df.rho, df.r_mean, s=1.2, lw=0, alpha=0.35, color=st.C["base_dark"], rasterized=True)
        ax.set_xlim(-0.3, 1.0)
        ax.set_xticks([0, 0.5, 1.0])
        ax.set_ylim(-0.3, 1.0)
        ax.plot([0, 1], [0, 1], ls=":", lw=0.5, color=st.C["base"])
        ax.text(0.04, 0.96, f"{st.NAME[ds]}\nρs = {p3.spearman(df.rho, df.r_mean):.2f}\nn = {len(df)}",
                transform=ax.transAxes, va="top", fontsize=5.5)
        ax.set_xlabel("Measured reliability ρ̂")
        if j == 0:
            ax.set_ylabel("Accuracy r (mean baseline)")
        else:
            ax.set_yticklabels([])
        axes.append(ax)
    st.label(axes[0], "a", x=-0.32)


def panel_b(ax):
    y = np.arange(len(CONF))
    for j, ds in enumerate(st.LINES):
        df = pd.read_csv(ROOT / "results" / P3[ds] / "per_target.csv")
        df = df[df.rho > 0.1]
        e = 1 - df.r_linear.to_numpy()
        rnd = e.mean() * (len(e) + 1) / (2 * len(e))  # 随机排序下 AUGRC 的期望
        for i, (col, _, colr) in enumerate(CONF):
            ax.scatter(rnd - p3.augrc(df[col].to_numpy(), e), y[i] + (j - 1.5) * 0.15, s=7, color=colr,
                       marker="osD^"[j], lw=0.3, edgecolor="white", zorder=3)
    ax.axvline(0, color=st.C["base"], lw=0.5)
    ax.set_yticks(y, [c[1] for c in CONF])
    ax.invert_yaxis()
    ax.set_xlabel("ΔAUGRC vs random (higher = better)")
    ax.set_title("Linear model, 4 cell lines", loc="left")
    for j, ds in enumerate(st.LINES):
        ax.scatter([], [], marker="osD^"[j], s=7, color=st.C["base_dark"], label=st.NAME[ds])
    ax.legend(loc="lower right", handletextpad=0.2, borderaxespad=0.2)
    st.label(ax, "b", x=-0.75)


def parse_metric_ci():
    txt = (ROOT / "results" / "gears_k562" / "metric_ci.txt").read_text()
    out = {}
    for blk in re.split(r"\n### 置信度：", txt)[1:]:
        name = blk.split("\n")[0].strip()
        for m in ["r_gears", "neg_mse", "neg_mse_top20"]:
            x = re.search(rf"^{m}\s+(\S+) \[(\S+), (\S+)\]\s+(\S+) \[(\S+), (\S+)\]", blk, re.M)
            out[(name, m)] = [float(v) for v in x.groups()]
    return out


def panel_c(ax):
    d = parse_metric_ci()
    confs = [("GEARS 不确定性", "GEARS uncertainty", st.C["bad"]), ("−NN 距离", "−NN distance", st.C["ours"]),
             ("预测范数", "Prediction norm", st.C["prior"])]
    metrics = [("r_gears", "Pearson r"), ("neg_mse", "−MSE\n(all genes)"), ("neg_mse_top20", "−MSE\n(top-20 genes)")]
    for i, (key, lab, colr) in enumerate(confs):
        for k, (m, _) in enumerate(metrics):
            v = d[(key, m)]
            x = k + (i - 1) * 0.22
            ax.errorbar(x - 0.05, v[0], yerr=[[v[0] - v[1]], [v[2] - v[0]]], fmt="o", ms=3, mfc="white", mec=colr,
                        ecolor=colr, elinewidth=0.6, mew=0.7, capsize=0)
            ax.errorbar(x + 0.05, v[3], yerr=[[v[3] - v[4]], [v[5] - v[3]]], fmt="o", ms=3, color=colr,
                        elinewidth=0.6, capsize=0)
        ax.plot([], [], "o", ms=3, color=colr, label=lab)
    ax.legend(loc="upper right", handletextpad=0.1, borderaxespad=0.1)
    ax.text(0.98, 0.03, "open: raw\nfilled: partial | effect size", transform=ax.transAxes, ha="right", va="bottom",
            fontsize=5.5, color=st.C["base_dark"])
    ax.axhline(0, color=st.C["base"], lw=0.5)
    ax.set_xticks(range(3), [m[1] for m in metrics])
    ax.set_ylabel("Spearman(confidence, accuracy)")
    ax.set_title("GEARS (K562, n = 1,086)", loc="left")
    ax.set_ylim(-0.6, 1.3)
    ax.set_yticks(np.arange(-0.6, 0.81, 0.2))
    st.label(ax, "c", x=-0.3)


def panel_d(ax, fig):
    u = pd.read_csv(ROOT / "results" / "gears_k562" / "unc_mechanism.csv")
    lo, hi = np.percentile(u.dvar, [2, 98])
    sc = ax.scatter(u.gears_unc, u.r_gears, c=np.clip(u.dvar, lo, hi), cmap="viridis", s=2, lw=0, rasterized=True)
    ax.set_xlabel("GEARS confidence exp(−mean log σ²)")
    ax.set_ylabel("Accuracy r (GEARS)")
    ax.text(0.04, 0.04, f"ρs = {p3.spearman(u.gears_unc, u.r_gears):.2f}", transform=ax.transAxes, ha="left", va="bottom")
    cb = fig.colorbar(sc, ax=ax, fraction=0.05, pad=0.02)
    cb.set_label("Cell-to-cell variance\nincrease (dispersion)", fontsize=5.5)
    cb.ax.tick_params(labelsize=5, width=0.5, length=1.5)
    cb.outline.set_linewidth(0.5)
    st.label(ax, "d", x=-0.3)


def main():
    st.apply()
    fig = plt.figure(figsize=(st.DOUBLE, 118 * st.MM))
    # 上下两行各用独立的网格，边距固定，导出宽度严格为 183 mm
    panel_a(fig, fig.add_gridspec(1, 4, left=0.075, right=0.985, top=0.94, bottom=0.6, wspace=0.12))
    bottom = fig.add_gridspec(1, 3, left=0.175, right=0.915, top=0.44, bottom=0.1, width_ratios=[1.05, 1.1, 1.05],
                              wspace=0.62)
    panel_b(fig.add_subplot(bottom[0]))
    panel_c(fig.add_subplot(bottom[1]))
    panel_d(fig.add_subplot(bottom[2]), fig)
    st.save(fig, ROOT / "results" / "figures" / "fig_c2")


if __name__ == "__main__":
    main()
