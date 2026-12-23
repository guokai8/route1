"""
fig1.py —— 主图 1：问题与方法示意（matplotlib 绘制的流程图，不含数据）

a  问题：未测扰动的预测误差 = 测量噪声底（由测量信度决定，不可学） + 模型缺口；现有置信度混淆两者
b  方法：测量前可得的信度先验（其他筛选中的同一基因、GO / 表达近邻、实验设计）→ 预测信度 ρ̃ 与误差尺度 σ(x)
   → 保形校准（深度匹配；可选 Γ-稳健）→ 每个扰动的误差上界 + FDR 受控的可信预测挑选
运行：.venv/bin/python -I -B code/figures/fig1.py → results/figures/fig1.{svg,pdf,png}
"""
import pathlib
import sys

import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
import style as st  # noqa: E402


def box(ax, x, y, w, h, text, fc, ec=None, fs=5.6, bold_first=True, tc="black"):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.006,rounding_size=0.012", fc=fc,
                                ec=ec or fc, lw=0.6))
    lines = text.split("\n")
    if bold_first:
        ax.text(x + w / 2, y + h - 0.022, lines[0], ha="center", va="top", fontsize=fs, fontweight="bold", color=tc)
        if len(lines) > 1:
            ax.text(x + w / 2, y + h - 0.075, "\n".join(lines[1:]), ha="center", va="top", fontsize=fs - 0.6,
                    linespacing=1.25, color=tc)
    else:
        ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs, linespacing=1.25, color=tc)


def arrow(ax, x0, y0, x1, y1, c="#606060"):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=6, lw=0.7, color=c,
                                 shrinkA=0, shrinkB=0))


def panel_a(ax):
    ax.set_axis_off()
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    box(ax, 0.0, 0.62, 0.3, 0.32, "Observed error\n1 − r of a prediction\nfor an unseen\nperturbation", "#EDEDED")
    box(ax, 0.38, 0.72, 0.28, 0.24, "Noise floor\nset by the reliability ρ\nof the measurement", "#E0E0F0")
    box(ax, 0.38, 0.44, 0.28, 0.24, "Model gap\nwhat the model has\nnot learned", "#F0E0D0")
    ax.text(0.33, 0.78, "=", fontsize=9, ha="center", va="center")
    ax.text(0.52, 0.70, "+", fontsize=8, ha="center", va="center")
    box(ax, 0.715, 0.62, 0.28, 0.32, "Problem\nconfidence scores mix\nthe two (Fig. 2);\nstandard conformal\nbounds ignore ρ (Fig. 4)", "#F6CFCB")
    arrow(ax, 0.665, 0.78, 0.71, 0.78)
    ax.text(0.0, 0.3, "Consequences", fontsize=6, fontweight="bold")
    ax.text(0.0, 0.25, "• Confidence validated against MSE can look valid, and against r look reversed\n"
                       "• Poorly measured perturbations are under-covered by error bounds\n"
                       "• Measured ρ is not available before a perturbation is screened",
            fontsize=5.4, va="top", linespacing=1.5)
    st.label(ax, "a", x=0.0, y=1.0)


def panel_b(ax):
    ax.set_axis_off()
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    blue, lilac = st.C["ours"], "#E0E0F0"
    srcs = [("Other screens, same gene", "reliability, effect size,\ncell count, model error"),
            ("GO / expression neighbours", "reliability and effect of\nsimilar genes (training only)"),
            ("Design", "planned cell count,\nbasal expression of target"),
            ("Model-side signals", "NN distance, prediction norm,\nmodel uncertainty")]
    for i, (h, b) in enumerate(srcs):
        y = 0.76 - i * 0.215
        box(ax, 0.0, y, 0.25, 0.18, f"{h}\n{b}", lilac if i < 3 else "#EDEDED", fs=5.4)
        arrow(ax, 0.255, y + 0.09, 0.32, 0.5 if i < 3 else 0.3)
    box(ax, 0.33, 0.42, 0.18, 0.2, "Reliability prior $\\tilde{\\rho}$\npredicted before\nthe screen", "#B4C0E4", fs=5.6)
    box(ax, 0.33, 0.16, 0.18, 0.2, "Error scale σ(x)\nfit on the training\npool only", "#B4C0E4", fs=5.6)
    arrow(ax, 0.42, 0.42, 0.42, 0.365)
    box(ax, 0.57, 0.3, 0.19, 0.4, "Calibration\nconformal score e / σ(x)\non held-out\nperturbations\n\n+ depth matching\n+ optional Γ-robust\nquantile", blue, fs=5.6, tc="white")
    arrow(ax, 0.515, 0.26, 0.565, 0.42)
    box(ax, 0.815, 0.54, 0.175, 0.22, "Error bounds\nper perturbation,\ncoverage 0.90 incl.\npoorly measured ones", "#DDF3DE", fs=5.4)
    box(ax, 0.815, 0.24, 0.175, 0.22, "Selection\ntrustworthy\npredictions\nwith FDR ≤ 0.2", "#DDF3DE", fs=5.4)
    arrow(ax, 0.765, 0.56, 0.81, 0.64)
    arrow(ax, 0.765, 0.44, 0.81, 0.36)
    ax.text(0.0, 0.0, "Evaluated with strict split conformal on four CRISPRi screens (K562, RPE1, HepG2, Jurkat), "
                      "under random, held-out GO family, annotation-depth, measurement-quality and sequencing-depth shifts; "
                      "linear model refit per split, GEARS with within-fold calibration.",
            fontsize=5.0, color=st.C["base_dark"], va="bottom", wrap=True)
    st.label(ax, "b", x=0.0, y=1.0)


def main():
    st.apply()
    fig = plt.figure(figsize=(st.DOUBLE, 70 * st.MM))
    gs = fig.add_gridspec(1, 2, width_ratios=[0.78, 1.22], left=0.01, right=0.99, top=0.95, bottom=0.04, wspace=0.06)
    panel_a(fig.add_subplot(gs[0]))
    panel_b(fig.add_subplot(gs[1]))
    st.save(fig, ROOT / "results" / "figures" / "fig1")


if __name__ == "__main__":
    main()
