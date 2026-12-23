"""
fig_ed.py —— Extended Data 图（C2 / C3 的支持证据），数字全部从分析输出读取

ED1  随机对半信度在细胞系中可用：伪靶基因（两条不同非靶向 guide 合并，真值信度 = 0）与真实靶基因的信度分布，
     4 个 Weissman 筛选 + X-Atlas（HCT116；HEK293T 校正前 / 后）
ED2  全部方法 × 全部移位 × 4 个细胞系：低信度组覆盖（热图）与边际覆盖
ED3  Γ-稳健校准的取舍：Γ ∈ {1（NCP-xline）, 2, 3} 在倾斜强度 λ 下的边际覆盖与有信息比例；保形选择 FDR / 功效（相对阈值）
ED4  深度模型 GEARS（K562）上的 C3：覆盖、有信息比例、AUGRC 与选择
运行：.venv/bin/python -I -B code/figures/fig_ed.py → results/figures/ed{1..4}.{svg,pdf,png}
"""
import pathlib
import re
import sys

import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT / "code" / "analysis"))
import c3_tables as tb  # noqa: E402
import style as st  # noqa: E402

R = ROOT / "results" / "c3"
OUT = ROOT / "results" / "figures"
NULL = {"k562": ROOT / "data" / "replogle2022" / "k562ess" / "k562ess",
        "rpe1": ROOT / "data" / "scperturb_agg" / "rpe1_replogle", "hepg2": ROOT / "data" / "scperturb_agg" / "hepg2_nadig",
        "jurkat": ROOT / "data" / "scperturb_agg" / "jurkat_nadig"}
LAMS = ["0", "0.3", "0.6", "0.9", "1.2"]


def tilt_sections(ds, kind="bounds", thr=""):
    b = tb.sections(R / (f"bounds_{ds}_linear.txt" if kind == "bounds" else f"select{thr}_{ds}_linear.txt"))
    t = tb.sections(R / (f"tiltcurve_bounds_{ds}.txt" if kind == "bounds" else f"tiltcurve_select{thr}_{ds}.txt"))
    return [b["random"], t["tilt_rho:0.3"], t["tilt_rho:0.6"], t["tilt_rho:0.9"], b["tilt_rho"]]


def ed1():
    """上排：Weissman 4 个筛选；下排：X-Atlas（HCT116 校正后、HEK293T 校正前 / 后）。"""
    xa = ROOT / "data" / "xatlas_agg_v2"
    panels = [(st.NAME[ds], NULL[ds]) for ds in st.LINES] + [
        ("HCT116 (X-Atlas)", xa / "xatlas_hct116_ntc1"),
        ("HEK293T, before correction", xa / "xatlas_hek293t"),
        ("HEK293T, after correction", xa / "xatlas_hek293t_ntc1")]
    fig, axes = plt.subplots(2, 4, figsize=(st.DOUBLE, 85 * st.MM), sharey=True, sharex=True)
    bins = np.linspace(-0.6, 1.0, 33)
    for ax, (title, pre) in zip(axes.flat, panels):
        nt = pd.read_csv(f"{pre}_null_test.csv")
        tg = pd.read_csv(f"{pre}_targets.csv")
        ax.hist(tg.RH_SB.dropna(), bins=bins, density=True, color=st.C["base"], label=f"Target guides (n = {tg.RH_SB.notna().sum():,})")
        ax.hist(nt.RH_SB, bins=bins, density=True, histtype="step", lw=1.0, color=st.C["bad"],
                label=f"Pseudo-targets (n = {len(nt)})")
        ax.axvline(0.5, ls="--", lw=0.6, color=st.C["base_dark"])
        ax.set_title(f"{title}\npseudo-targets ≥ 0.5: {(nt.RH_SB >= 0.5).mean():.0%}", loc="left", fontsize=5.6, linespacing=1.3)
        ax.legend(loc="upper left", fontsize=4.6, handlelength=1.0)
    axes[0, 0].set_ylim(0, 13)  # 留出图例的位置
    for ax in axes[1]:
        ax.set_xlabel("Split-half reliability (SB)")
    for ax in axes[:, 0]:
        ax.set_ylabel("Density")
    ax = axes[1, 3]
    ax.set_axis_off()
    ax.text(0.0, 0.95, "X-Atlas correction: control cells matched\nwithin sequencing batch, then the first\n"
                       "principal axis of non-targeting guide\nresponses (estimated from control guides\n"
                       "only) removed from every response.",
            fontsize=5.0, va="top", transform=ax.transAxes, linespacing=1.4)
    st.label(axes[0, 0], "a", x=-0.25, y=1.22)
    st.label(axes[1, 0], "b", x=-0.25, y=1.22)
    fig.subplots_adjust(left=0.08, right=0.99, top=0.9, bottom=0.1, wspace=0.12, hspace=0.5)
    st.save(fig, OUT / "ed1")


def ed2():
    kinds = ["random", "half_depth", "tilt_study", "family", "tilt_rho"]
    meth = ["SCP", "NCP-model", "NCP-design", "NCP-prior", "NCP-xline", "NCP-nocell", "CQR-xline", "Mondrian", "WCP-xline",
            "Rob2-xline", "Rob3-xline", "Oracle-Mond", "Oracle-CQR", "DM-NCP-xline"]
    # Weissman 4 个筛选 + X-Atlas 2 个（只有 random / half_depth / tilt_study / family / tilt_rho；DM 行不适用 tilt_study / family）
    ALL_DS = st.LINES + ["hct116", "hek293t"]
    DS_NAME = {**{k: st.NAME[k] for k in st.LINES}, "hct116": "HCT116*", "hek293t": "HEK293T*"}
    cols = [(k, ds) for k in kinds for ds in ALL_DS]
    n_ds = len(ALL_DS)
    low = np.full((len(meth), len(cols)), np.nan)
    marg = np.full_like(low, np.nan)
    for j, (k, ds) in enumerate(cols):
        f = R / f"bounds_{ds}_linear.txt"
        if not f.exists():
            continue
        secs = tb.sections(f)
        if k not in secs:
            continue
        sec = secs[k]
        for i, m in enumerate(meth):
            v = tb.bound_row(sec, m)
            if v:
                marg[i, j], low[i, j] = v[0], v[1]
    fig, axes = plt.subplots(2, 1, figsize=(st.DOUBLE, 120 * st.MM))
    for ax, M, lab, pl in [(axes[0], marg, "Marginal coverage", "a"), (axes[1], low, "Coverage, lowest-reliability third", "b")]:
        st.label(ax, pl, x=-0.1, y=1.04)
        im = ax.imshow(M, cmap="RdBu", norm=TwoSlopeNorm(vmin=0.6, vcenter=0.9, vmax=1.0), aspect="auto")
        for i in range(M.shape[0]):
            for j in range(M.shape[1]):
                if np.isfinite(M[i, j]):
                    ax.text(j, i, f"{M[i, j]:.2f}"[1:], ha="center", va="center", fontsize=4.2,
                            color="white" if (M[i, j] < 0.72 or M[i, j] > 0.965) else "black")
        ax.set_yticks(range(len(meth)), meth, fontsize=5)
        ax.set_xticks(range(len(cols)), [DS_NAME[ds] for _, ds in cols], rotation=90, fontsize=4.8)
        for j in range(1, len(kinds)):
            ax.axvline(n_ds * j - 0.5, color="white", lw=1.2)
        for j, k in enumerate(kinds):
            ax.text(n_ds * j + (n_ds - 1) / 2, -1.0, k, ha="center", fontsize=5.5)
        cb = fig.colorbar(im, ax=ax, fraction=0.02, pad=0.01)
        cb.set_label(lab, fontsize=5.5)
        cb.ax.tick_params(labelsize=5)
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0)
    fig.subplots_adjust(left=0.1, right=0.97, top=0.95, bottom=0.07, hspace=0.35)
    st.save(fig, OUT / "ed2")


def ed3():
    fig, axes = plt.subplots(3, 4, figsize=(st.DOUBLE, 120 * st.MM), sharex=True)
    gam = [("NCP-xline", "Γ = 1", st.C["ours"]), ("Rob2-xline", "Γ = 2", st.C["robust"]), ("Rob3-xline", "Γ = 3", "#7FBFC6")]
    lam = [float(x) for x in LAMS]
    for j, ds in enumerate(st.LINES):
        secs = tilt_sections(ds)
        for m, lab, c in gam:
            axes[0, j].plot(lam, [tb.bound_row(s, m)[0] for s in secs], "-o", ms=2, color=c, label=lab)
            axes[1, j].plot(lam, [tb.bound_row(s, m)[2] for s in secs], "-o", ms=2, color=c)
        axes[0, j].plot(lam, [tb.bound_row(s, "Oracle-Mond")[0] for s in secs], "--", lw=0.8, color=st.C["oracle"], label="Oracle")
        axes[0, j].axhline(0.9, ls=":", lw=0.6, color=st.C["base_dark"])
        axes[0, j].set_ylim(0.6, 1.0)
        axes[1, j].set_ylim(0, 0.75)
        axes[0, j].set_title(st.NAME[ds], loc="left")
        ssecs = tilt_sections(ds, "select", "_rel")
        for m, lab, c in [("xline-conf", "Γ = 1", st.C["ours"]), ("xline-rob2", "Γ = 2", st.C["robust"]),
                          ("xline-rob3", "Γ = 3", "#7FBFC6")]:
            axes[2, j].plot(lam, [tb.sel_row(s, m)[0] for s in ssecs], "-o", ms=2, color=c)
            axes[2, j].plot(lam, [tb.sel_row(s, m)[2] for s in ssecs], "--s", ms=2, lw=0.7, color=c, alpha=0.7)
        axes[2, j].axhline(0.2, ls=":", lw=0.6, color=st.C["base_dark"])
        axes[2, j].set_ylim(0, 1)
        axes[2, j].set_xlabel("Quality tilt λ")
        axes[2, j].set_xticks(lam, LAMS)
        if j:
            for i in range(3):
                axes[i, j].set_yticklabels([])
    axes[0, 0].set_ylabel("Marginal coverage")
    axes[1, 0].set_ylabel("Informative bounds\n(upper bound < 0.8)")
    axes[2, 0].set_ylabel("Selection: FDR (solid)\npower (dashed)")
    axes[0, 0].legend(loc="lower left", fontsize=5, handlelength=1.2)
    for i, pl in enumerate("abc"):
        st.label(axes[i, 0], pl, x=-0.42)
    fig.subplots_adjust(left=0.09, right=0.99, top=0.95, bottom=0.08, hspace=0.3, wspace=0.1)
    st.save(fig, OUT / "ed3")


def ed4():
    txt = (R / "gears_k562.txt").read_text()
    rows = {}
    for m in ["SCP", "NCP-model", "NCP-xline", "Rob2-xline", "Rob3-xline", "Oracle-Mond"]:
        x = re.search(rf"^{re.escape(m)}\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)", txt, re.M)
        rows[m] = [float(v) for v in x.groups()]
    sel = {}
    for m in ["model-plugin", "model-conf", "xline-plugin", "xline-conf"]:
        x = re.search(rf"^{re.escape(m)}\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)", txt, re.M)
        sel[m] = [float(v) for v in x.groups()]
    lab = {"SCP": "Standard", "NCP-model": "+ model\nconfidence", "NCP-xline": "+ cross-line\nprior", "Rob2-xline": "Γ = 2",
           "Rob3-xline": "Γ = 3", "Oracle-Mond": "Oracle"}
    col = {"SCP": st.C["base"], "NCP-model": st.C["base_dark"], "NCP-xline": st.C["ours"], "Rob2-xline": st.C["robust"],
           "Rob3-xline": "#7FBFC6", "Oracle-Mond": st.C["oracle"]}
    fig, axes = plt.subplots(1, 4, figsize=(st.DOUBLE, 48 * st.MM))
    ms = list(rows)
    x = np.arange(len(ms))
    for ax, k, yl, ylim in [(axes[0], 1, "Coverage, lowest-reliability third", (0.7, 1.0)),
                            (axes[1], 3, "Informative bounds (< 0.8)", (0, 0.5)), (axes[2], 4, "AUGRC (lower = better)", (0.25, 0.33))]:
        ax.bar(x, [rows[m][k] for m in ms], color=[col[m] for m in ms], width=0.75)
        ax.set_xticks(x, [lab[m] for m in ms], fontsize=4.6, rotation=90)
        ax.set_ylabel(yl)
        ax.set_ylim(*ylim)
        if k == 1:
            ax.axhline(0.9, ls="--", lw=0.6, color=st.C["base_dark"])
    ax = axes[3]
    for i, (m, l, c) in enumerate([("model-conf", "Model confidence", st.C["base_dark"]), ("xline-conf", "+ cross-line prior", st.C["ours"])]):
        ax.bar(i - 0.18, sel[m][0], width=0.34, color=c, alpha=0.45)
        ax.bar(i + 0.18, sel[m][2], width=0.34, color=c)
    ax.set_xticks([0, 1], ["Model\nconfidence", "+ cross-line\nprior"], fontsize=5)
    ax.axhline(0.2, ls="--", lw=0.6, color=st.C["base_dark"])
    ax.set_ylabel("FDR (light) / power (dark)")
    ax.set_ylim(0, 1)
    for ax, pl in zip(axes, "abcd"):
        st.label(ax, pl, x=-0.35)
    fig.suptitle("GEARS, K562 (5-fold cross-fitted predictions; calibration/test split within each fold, 100 splits)",
                 x=0.5, y=0.99, ha="center", va="top", fontsize=6)
    fig.subplots_adjust(left=0.06, right=0.99, top=0.8, bottom=0.3, wspace=0.45)
    st.save(fig, OUT / "ed4")


def main():
    st.apply()
    ed1()
    ed2()
    ed3()
    ed4()


if __name__ == "__main__":
    main()
