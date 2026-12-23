"""
export_r_data.py —— 从分析输出导出 R（ggplot2）作图所需的 CSV，写到 results/figures_r/<图>/data/
运行：.venv/bin/python -I -B code/figures/export_r_data.py
"""
import pathlib
import re
import sys

import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "code" / "analysis"))
import c3_tables as tb  # noqa: E402

R = ROOT / "results" / "figures_r"
C3 = ROOT / "results" / "c3"
DS = ["k562", "rpe1", "hepg2", "jurkat"]
NAME = {"k562": "K562", "rpe1": "RPE1", "hepg2": "HepG2", "jurkat": "Jurkat", "hct116": "HCT116*", "hek293t": "HEK293T*"}
PHASE3 = {"k562": ROOT / "results" / "k562_phase3", "rpe1": ROOT / "results" / "phase3_rpe1",
          "hepg2": ROOT / "results" / "phase3_hepg2", "jurkat": ROOT / "results" / "phase3_jurkat"}
SCORE_EN = {"rho（实测信度, oracle）": "Measured reliability ρ̂ (oracle)", "nn（−NN 距离）": "-NN distance",
            "norm（预测范数）": "Prediction norm", "emb（−嵌入新颖度）": "-Embedding novelty",
            "ncells（细胞数）": "Cell count", "basal（靶基因基线表达）": "Target basal expression"}


def tilt_rows(ds, kind):
    """λ = 0（random）、0.3–0.9（倾斜曲线）、1.2（tilt_rho）的 (λ, 段落) 列表。"""
    if kind == "bounds":
        b, t = tb.sections(C3 / f"bounds_{ds}_linear.txt"), tb.sections(C3 / f"tiltcurve_bounds_{ds}.txt")
    else:
        b, t = tb.sections(C3 / f"select_rel_{ds}_linear.txt"), tb.sections(C3 / f"tiltcurve_select_rel_{ds}.txt")
    return [(0.0, b["random"])] + [(float(k.split(":")[1]), v) for k, v in t.items()] + [(1.2, b["tilt_rho"])]


def fig2():
    d = R / "fig2" / "data"
    pd.concat([pd.read_csv(PHASE3[ds] / "per_target.csv").assign(cell_line=NAME[ds])
               [["target", "rho", "r_mean", "n_cells", "cell_line"]] for ds in DS]
              ).to_csv(d / "fig2a_accuracy_vs_rho.csv", index=False)
    rows = []
    for ds in DS:
        txt = (PHASE3[ds] / "summary.txt").read_text()
        block = re.search(r"C2：线性模型，原始 r.*?\n(.*?)(?:\n\n|\n###)", txt, re.S).group(1)
        rand = float(re.search(r"随机\s+([\d.]+)", block).group(1))
        for line in block.split("\n"):
            m = re.match(r"\s*(.*?)\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s+([\d.]+)\s*$", line.strip())
            if m and "置信度" not in line:
                rows.append(dict(cell_line=NAME[ds], score_raw=m.group(1), score=SCORE_EN.get(m.group(1), m.group(1)),
                                 rhos=float(m.group(2)), partial=float(m.group(4)), augrc=float(m.group(5)),
                                 rand_augrc=rand, delta_augrc=rand - float(m.group(5))))
    pd.DataFrame(rows).to_csv(d / "fig2b_delta_augrc.csv", index=False)
    rows, score = [], None
    names = {"GEARS 不确定性": "gears_unc", "−NN 距离": "nn_dist", "预测范数": "pred_norm"}
    lab = {"r_gears": "Pearson r", "neg_mse": "-MSE (all genes)", "neg_mse_top20": "-MSE (top 20)"}
    for line in (ROOT / "results" / "gears_k562" / "metric_ci.txt").read_text().split("\n"):
        if m := re.match(r"### 置信度：(.+)", line):
            score = names[m.group(1).strip()]
        m = re.match(r"(\S+)\s+([-\d.]+)\s+\[([-\d.]+),\s*([-\d.]+)\]\s+([-\d.]+)\s+\[([-\d.]+),\s*([-\d.]+)\]", line.strip())
        if m and score:
            v = [float(x) for x in m.groups()[1:]]
            rows.append(dict(score=score, metric=m.group(1), rhos=v[0], lo=v[1], hi=v[2], partial=v[3], p_lo=v[4],
                             p_hi=v[5], metric_label=lab[m.group(1)]))
    pd.DataFrame(rows).to_csv(d / "fig2c_metric_ci.csv", index=False)
    pd.read_csv(ROOT / "results" / "gears_k562" / "unc_mechanism.csv").to_csv(d / "fig2d_mechanism.csv", index=False)
    pd.read_csv(ROOT / "results" / "gears_k562" / "per_target.csv").to_csv(d / "fig2cd_gears_per_target.csv", index=False)


def fig4():
    """审稿修改：主方法改为严格前瞻（NCP-nocell，不含目标筛选自己的细胞数）；数据来自 results/c3/v2；
    面板 a 加划分间蒙特卡洛标准误（results/c3/v2/reps/bounds_<ds>.csv）。"""
    # v3（2026-12-07）：主方法 Mond-prior（NCP-nocell 分数按先验可得性分层校准），数据来自 results/c3/v3
    d = R / "fig4" / "data"
    V2 = C3 / "v3"
    la = {"SCP": "Standard", "NCP-model": "+ model\nconfidence", "NCP-prior": "+ neighbour\nprior",
          "Mond-prior": "+ cross-line\nprior", "Rob2-prior": "Γ = 2 robust", "Oracle-Mond": "Oracle\n(measured ρ̂)"}
    lb = {"SCP": "Standard", "Mond-prior": "+ cross-line prior", "DM-SCP": "DM standard", "DM-Mond-prior": "DM + prior"}
    lc = {"SCP": "Standard", "Mond-prior": "+ cross-line prior", "Rob2-prior": "Γ = 2", "Oracle-Mond": "Oracle"}
    ld = {"model-conf": "Model\nconfidence", "prior-conf": "+ neighbour\nprior", "nocell-conf": "+ cross-line\nprior"}
    a, b, c, s = [], [], [], []
    for ds in DS:
        sec = tb.sections(V2 / f"bounds_{ds}_linear.txt")
        reps = pd.read_csv(V2 / "reps" / f"bounds_{ds}.csv")
        reps = reps[reps.kind == "random"]
        for m, l in la.items():
            v = tb.bound_row(sec["random"], m)
            x = reps[reps.method == m].cov_t0
            a.append(dict(cell_line=NAME[ds], method=l, marg=v[0], low=v[1], info=v[2], augrc=v[3],
                          low_se=x.std(ddof=1) / np.sqrt(len(x))))
        for m, l in lb.items():
            v = tb.bound_row(sec["half_depth"], m)
            b.append(dict(cell_line=NAME[ds], method=l, marg=v[0], low=v[1]))
        tt = tb.sections(V2 / f"tiltcurve_bounds_{ds}.txt")
        for lam, sc in [(0.0, sec["random"])] + [(float(k.split(":")[1]), v) for k, v in tt.items()] + [(1.2, sec["tilt_rho"])]:
            for m, l in lc.items():
                v = tb.bound_row(sc, m)
                c.append(dict(cell_line=NAME[ds], method=l, lam=lam, marg=v[0], low=v[1]))
        for m, l in ld.items():
            v = tb.sel_row(tb.sections(V2 / f"select_rel_{ds}_linear.txt")["random"], m)
            s.append(dict(cell_line=NAME[ds], method=l, fdr=v[0], power=v[2]))
    for df, f in [(a, "fig4a_coverage_random"), (b, "fig4b_half_depth"), (c, "fig4c_tilt_curve"), (s, "fig4d_selection")]:
        pd.DataFrame(df).to_csv(d / f"{f}.csv", index=False)


def ed1():
    pre = {"K562": "data/replogle2022/k562ess/k562ess", "RPE1": "data/scperturb_agg/rpe1_replogle",
           "HepG2": "data/scperturb_agg/hepg2_nadig", "Jurkat": "data/scperturb_agg/jurkat_nadig",
           "HCT116*": "data/xatlas_agg_v2/xatlas_hct116_ntc1", "HEK293T* (before)": "data/xatlas_agg_v2/xatlas_hek293t",
           "HEK293T* (after)": "data/xatlas_agg_v2/xatlas_hek293t_ntc1"}
    parts = []
    for name, p in pre.items():
        for suf, typ in [("_null_test.csv", "pseudo-target"), ("_targets.csv", "target")]:
            parts.append(pd.read_csv(ROOT / (p + suf))[["RH_SB"]].assign(cell_line=name, type=typ))
    df = pd.concat(parts)
    df = pd.concat([df[df.type == "pseudo-target"], df[df.type == "target"]])  # 与最初导出的行序一致
    df[["cell_line", "type", "RH_SB"]].to_csv(R / "ed1" / "data" / "ed1_null_test.csv", index=False)


def ed2():
    meth = ["SCP", "NCP-model", "NCP-design", "NCP-prior", "NCP-xline", "NCP-nocell", "CQR-xline", "Mondrian",
            "WCP-xline", "Rob2-xline", "Rob3-xline", "Oracle-Mond", "Oracle-CQR", "DM-NCP-xline"]
    rows = []
    for kind in ["random", "half_depth", "tilt_study", "family", "tilt_rho"]:
        for ds in DS + ["hct116", "hek293t"]:
            for m in meth:
                v = tb.bound_row(tb.sections(C3 / f"bounds_{ds}_linear.txt")[kind], m)
                if v:
                    rows.append(dict(kind=kind, cell_line=NAME[ds], method=m, marg=v[0], low=v[1]))
    pd.DataFrame(rows).to_csv(R / "ed2" / "data" / "ed2_heatmap.csv", index=False)


def ed3():
    gb = {"NCP-xline": "Γ = 1", "Rob2-xline": "Γ = 2", "Rob3-xline": "Γ = 3", "Oracle-Mond": "Oracle"}
    gs = {"xline-conf": "Γ = 1", "xline-rob2": "Γ = 2", "xline-rob3": "Γ = 3"}
    b, s = [], []
    for ds in DS:
        for lam, sec in tilt_rows(ds, "bounds"):
            for m, g in gb.items():
                v = tb.bound_row(sec, m)
                b.append(dict(cell_line=NAME[ds], gamma=g, lam=lam, marg=v[0], info=v[2]))
        for lam, sec in tilt_rows(ds, "select"):
            for m, g in gs.items():
                v = tb.sel_row(sec, m)
                s.append(dict(cell_line=NAME[ds], gamma=g, lam=lam, fdr=v[0], power=v[2]))
    pd.DataFrame(b).to_csv(R / "ed3" / "data" / "ed3_bounds.csv", index=False)
    pd.DataFrame(s).to_csv(R / "ed3" / "data" / "ed3_select.csv", index=False)


def ed4():
    lab = {"SCP": "Standard", "NCP-model": "+ model conf", "NCP-xline": "+ cross-line prior", "Rob2-xline": "Γ = 2",
           "Rob3-xline": "Γ = 3", "Oracle-Mond": "Oracle"}
    b, s = [], []
    for model, f in [("GEARS", "gears_k562.txt"), ("scGPT", "scgpt_k562.txt")]:
        txt = (C3 / f).read_text()
        for m, l in lab.items():
            x = re.search(rf"^{re.escape(m)}\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)", txt, re.M)
            b.append(dict(model=model, method=l, marg=float(x.group(1)), low=float(x.group(2)), augrc=float(x.group(5)),
                          info=float(x.group(4))))
        for m in ["model-conf", "xline-conf"]:
            x = re.search(rf"^{re.escape(m)}\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)", txt, re.M)
            s.append(dict(model=model, method=m, fdr=float(x.group(1)), power=float(x.group(3))))
    pd.DataFrame(b).to_csv(R / "ed4" / "data" / "ed4_gears_bounds.csv", index=False)
    pd.DataFrame(s).to_csv(R / "ed4" / "data" / "ed4_gears_select.csv", index=False)


def fig3():
    """C1（无克隆标记时的信度诊断）：每条非靶向 guide 的信度、模拟汇总、HEK293T 主轴得分、信度估错的下游后果。"""
    import c1_diagnostics as c1
    d = R / "fig3" / "data"
    parts = []
    for name, f in c1.SCREENS:
        _, g = c1.diagnose(*f(), return_guides=True)
        parts.append(pd.DataFrame(dict(screen=name, rh=g["rh"], rh_c=g["rh_c"], n_cells=g["n_cells"])))
    pd.concat(parts).to_csv(d / "c1a_guides.csv", index=False)
    sim = pd.read_csv(ROOT / "checks" / "sim_c1_diagnostics.csv")
    sim = sim[sim.f_axis == 0].groupby("scenario", sort=False)[["rh_med", "rh_c_med", "dose", "pc1"]].mean().reset_index()
    sim.to_csv(d / "c1c_sim.csv", index=False)
    pd.read_csv(ROOT / "results" / "c1" / "axis_scores.csv").to_csv(d / "c1d_axis_scores.csv", index=False)
    rows = []
    for line in (ROOT / "results" / "c1" / "axis_crosslab.txt").read_text().splitlines():
        m = re.match(r"(\S+)\s.*\|cos\| ([\d.]+).*r = ([+-][\d.]+)（置换 95% \[([+-][\d.]+), ([+-][\d.]+)\]", line)
        if m:
            rows.append(dict(screen=m.group(1), cos=float(m.group(2)), r=float(m.group(3)), lo=float(m.group(4)), hi=float(m.group(5))))
    pd.DataFrame(rows).to_csv(d / "c1d_crosslab.csv", index=False)
    rows = []
    for ver, bf, sf in [("Corrected", C3 / "bounds_hek293t_linear.txt", C3 / "select_rel_hek293t_linear.txt"),
                        ("Uncorrected", ROOT / "results" / "c1" / "bounds_hek293t_rhoraw.txt",
                         ROOT / "results" / "c1" / "select_rel_hek293t_rhoraw.txt")]:
        for kind in ["random", "tilt_rho"]:
            sec = tb.sections(bf)[kind]
            x = re.search(r"^SCP\s+\S+\s+\S+ \[[\d.,]+\]\s+(\S+)\s+(\S+)\s+(\S+)", sec, re.M)
            rows.append(dict(version=ver, shift=kind, prior_r=tb.rr(sec, "xline"), scp_marg=tb.bound_row(sec, "SCP")[0],
                             scp_low=float(x.group(1)), scp_high=float(x.group(3)), ncp_low=tb.bound_row(sec, "NCP-xline")[1],
                             power=tb.sel_row(tb.sections(sf)[kind], "xline-conf")[2]))
    pd.DataFrame(rows).to_csv(d / "c1e_downstream.csv", index=False)
    # g：T 细胞 12 个样本，随机对半 vs 克隆不相交（每条非靶向 guide 的信度；D1 / D2 静息本地运行，其余 Colab）
    gz = pd.concat([pd.read_csv(ROOT / "results" / "c1" / f) for f in ["c1_zhu_guides_local.csv", "c1_zhu_guides.csv"]])
    rows = []
    gz = gz[gz.rh_cls.notna()]  # 配对比较：只用两类别各 ≥ 5 个细胞、两种拆分都能算的同一批 guide
    for smp, g in gz.groupby("sample"):
        for col, lab in [("rh", "Random halves"), ("rh_cls", "Clone-disjoint halves")]:
            v = g[col].dropna()
            rows.append(dict(sample=smp, donor=smp[:2], cond=smp[3:], halves=lab, n=len(v), med=v.median(),
                             q25=v.quantile(0.25), q75=v.quantile(0.75), f05=(v >= 0.5).mean()))
    pd.DataFrame(rows).to_csv(d / "c1g_zhu_samples.csv", index=False)


if __name__ == "__main__":
    for f in (fig2, fig3, fig4, ed1, ed2, ed3, ed4):
        f()
        print(f.__name__, "ok")
