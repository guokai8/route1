"""
fig_c3.py —— 主图 C3：跨细胞系信度先验恢复低信度扰动的覆盖；Γ-稳健校准应对看不到的质量移位；有 FDR 保证的可信预测挑选

a  随机划分：测试集中实测信度最低三分之一扰动的覆盖率（目标 0.90），各方法 × 4 个细胞系
b  浅测量（只用一半细胞）：边际覆盖，深度匹配前后
c  质量倾斜强度 λ（测试集偏向低信度、先验看不出）下的边际覆盖，4 个细胞系
d  保形选择（随机划分，目标 FDR 0.2）：功效；实际 FDR 范围写在图中
数据：results/c3/ 下的输出文件（解析函数复用 code/analysis/c3_tables.py）
运行：.venv/bin/python -I -B code/figures/fig_c3.py [rel|abs]（默认 rel） → results/figures/fig_c3.{svg,pdf,png}
"""
import pathlib
import sys

import matplotlib.pyplot as plt
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT / "code" / "analysis"))
import c3_tables as tb  # noqa: E402
import style as st  # noqa: E402

R = ROOT / "results" / "c3"
MARK = dict(zip(st.LINES, "osD^"))
METH_A = [("SCP", "Standard\nconformal", st.C["base"]), ("NCP-model", "+ model\nconfidence", st.C["base_dark"]),
          ("NCP-prior", "+ neighbour\nprior", st.C["prior"]), ("NCP-xline", "+ cross-line\nprior", st.C["ours"]),
          ("Rob2-xline", "Γ = 2\nrobust", st.C["robust"]), ("Oracle-Mond", "Measured ρ̂\n(oracle)", st.C["oracle"])]


def jitter(j):
    return (j - 1.5) * 0.12


def panel_a(ax):
    for j, ds in enumerate(st.LINES):
        sec = tb.sections(R / f"bounds_{ds}_linear.txt")["random"]
        for i, (m, _, c) in enumerate(METH_A):
            ax.scatter(i + jitter(j), tb.bound_row(sec, m)[1], marker=MARK[ds], s=10, color=c, lw=0.3, edgecolor="white", zorder=3)
    ax.axhline(0.9, ls="--", lw=0.6, color=st.C["base_dark"])
    ax.set_xticks(range(len(METH_A)), [m[1] for m in METH_A], fontsize=5.2)
    ax.set_ylabel("Coverage, lowest-reliability third")
    ax.set_ylim(0.7, 1.0)
    ax.set_title("Random split (target 0.90)", loc="left")
    for ds in st.LINES:
        ax.scatter([], [], marker=MARK[ds], s=10, color=st.C["base_dark"], label=st.NAME[ds])
    ax.legend(loc="lower right", ncol=2, handletextpad=0.1, columnspacing=0.6, borderaxespad=0.1)
    st.label(ax, "a", x=-0.12)


def panel_b(ax):
    meth = [("SCP", "Standard", st.C["base"]), ("NCP-xline", "+ cross-line prior", st.C["prior"]),
            ("DM-NCP-xline", "+ depth matching", st.C["ours"])]
    w = 0.25
    for j, ds in enumerate(st.LINES):
        sec = tb.sections(R / f"bounds_{ds}_linear.txt")["half_depth"]
        for i, (m, lab, c) in enumerate(meth):
            ax.bar(j + (i - 1) * w, tb.bound_row(sec, m)[0], width=w * 0.92, color=c, label=lab if j == 0 else None)
    ax.axhline(0.9, ls="--", lw=0.6, color=st.C["base_dark"])
    ax.set_xticks(range(4), [st.NAME[d] for d in st.LINES])
    ax.set_ylabel("Marginal coverage")
    ax.set_title("Shallower test screen (half the cells)", loc="left")
    ax.legend(loc="upper left", ncol=3, handletextpad=0.2, columnspacing=0.5, borderaxespad=0.1, fontsize=5)
    ax.set_ylim(0.75, 0.97)
    ax.set_yticks([0.75, 0.80, 0.85, 0.90, 0.95])
    st.label(ax, "b", x=-0.2)


def panel_c(fig, gs):
    meth = [("SCP", "Standard", st.C["base"]), ("NCP-xline", "+ cross-line prior", st.C["ours"]),
            ("Rob2-xline", "Γ = 2 robust", st.C["robust"]), ("Oracle-Mond", "Oracle", st.C["oracle"])]
    axes = []
    for j, ds in enumerate(st.LINES):
        ax = fig.add_subplot(gs[j])
        b = tb.sections(R / f"bounds_{ds}_linear.txt")
        t = tb.sections(R / f"tiltcurve_bounds_{ds}.txt")
        secs = [b["random"], t["tilt_rho:0.3"], t["tilt_rho:0.6"], t["tilt_rho:0.9"], b["tilt_rho"]]
        lam = [0, 0.3, 0.6, 0.9, 1.2]
        for m, lab, c in meth:
            ax.plot(lam, [tb.bound_row(s, m)[0] for s in secs], "-o", ms=2, lw=0.9, color=c, label=lab)
        ax.axhline(0.9, ls="--", lw=0.6, color=st.C["base_dark"])
        ax.set_ylim(0.45, 1.0)
        ax.set_xticks(lam, ["0", "", "0.6", "", "1.2"])
        ax.set_title(st.NAME[ds], loc="left", fontsize=6)
        ax.set_xlabel("Quality tilt λ")
        if j == 0:
            ax.set_ylabel("Marginal coverage")
        else:
            ax.set_yticklabels([])
        axes.append(ax)
    axes[0].legend(loc="lower left", handlelength=1.2, handletextpad=0.3, borderaxespad=0.1, fontsize=5)
    st.label(axes[0], "c", x=-0.45)


def panel_d(ax, thr):
    meth = [("model-conf", "Model confidence", st.C["base_dark"]), ("prior-conf", "+ neighbour prior", st.C["prior"]),
            ("xline-conf", "+ cross-line prior", st.C["ours"])]
    src = "select_{}_linear.txt" if thr == "abs" else "select_rel_{}_linear.txt"
    w, fdr = 0.27, []
    for j, ds in enumerate(st.LINES):
        sec = tb.sections(R / src.format(ds))["random"]
        for i, (m, lab, c) in enumerate(meth):
            v = tb.sel_row(sec, m)
            fdr.append(v[0])
            ax.bar(j + (i - 1) * w, v[2], width=w * 0.92, color=c, label=lab if j == 0 else None)
    ax.set_xticks(range(4), [st.NAME[d] for d in st.LINES])
    ax.set_ylim(0, 1.32)
    ax.set_yticks(np.arange(0, 1.01, 0.2))
    ax.set_ylabel("Power (good predictions selected)")
    ax.set_title("Selecting trustworthy predictions" + (" (r > 0.3)" if thr == "abs" else " (r > training median)")
                 + f"\nconformal selection, target FDR 0.2 (realized {min(fdr):.2f}–{max(fdr):.2f})", loc="left")
    ax.legend(loc="upper left", handletextpad=0.3, borderaxespad=0.1, fontsize=5)
    st.label(ax, "d", x=-0.2)


def main(thr="rel"):
    st.apply()
    fig = plt.figure(figsize=(st.DOUBLE, 125 * st.MM))
    outer = fig.add_gridspec(2, 1, height_ratios=[1, 1], hspace=0.5)
    top = outer[0].subgridspec(1, 2, width_ratios=[1.55, 1], wspace=0.3)
    panel_a(fig.add_subplot(top[0]))
    panel_b(fig.add_subplot(top[1]))
    bot = outer[1].subgridspec(1, 2, width_ratios=[1.55, 1], wspace=0.3)
    panel_c(fig, bot[0].subgridspec(1, 4, wspace=0.12))
    panel_d(fig.add_subplot(bot[1]), thr)
    fig.subplots_adjust(left=0.065, right=0.99, top=0.93, bottom=0.09)
    st.save(fig, ROOT / "results" / "figures" / "fig_c3")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "rel")
