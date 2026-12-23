"""
export_supp_tables.py —— 把 c3_tables.py 生成的补充表拆成每表一个文件夹：
  results/supp_tables/supp_table_<nn>/{data/（该表用到的原始输出）, code/（本脚本与 c3_tables.py 的副本）, output/table_<n>.{md,csv}}
运行：.venv/bin/python -I -B code/analysis/export_supp_tables.py
"""
import io
import pathlib
import re
import shutil
import sys
from contextlib import redirect_stdout

import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
import c3_tables as tb  # noqa: E402

OUT = ROOT / "results" / "supp_tables"
C3 = ROOT / "results" / "c3"
DS = tb.DS
# 每张表依赖的原始输出（文件名模板，{} = 数据集）
SOURCES = {
    "1": ["bounds_{}_linear.txt"], "2": ["bounds_{}_linear.txt"], "3": ["bounds_{}_linear.txt"],
    "4": ["bounds_{}_linear.txt"], "5": ["bounds_{}_linear.txt", "tiltcurve_bounds_{}.txt"],
    "6": ["select_{}_linear.txt"], "7": ["select_{}_linear.txt", "tiltcurve_select_{}.txt"],
    "6b": ["select_rel_{}_linear.txt"], "7b": ["select_rel_{}_linear.txt", "tiltcurve_select_rel_{}.txt"],
    "8": ["xsrc_bounds_*.txt", "bounds_{}_linear.txt"],
}


# 英文版（投稿用）：表题、列名与单元格中的中文
TITLE_EN = {
    "1": "Correlation between predicted (ρ̃) and measured (ρ̂) reliability on test perturbations (median over splits)",
    "2": "Conformal error bounds: marginal coverage / coverage of the lowest-reliability third (target 0.90)",
    "3": "Half-depth test screens: marginal coverage / lowest-reliability-third coverage, with depth-matched (DM) calibration",
    "4": "Random splits: fraction of informative bounds (upper bound < 0.8) / AUGRC",
    "5": "Quality-tilt strength λ: marginal coverage / lowest-reliability-third coverage",
    "6": "Conformal selection, realized FDR / power (fixed threshold r > 0.3, target FDR 0.2; Weissman screens only)",
    "6b": "Conformal selection, realized FDR / power (relative threshold r > training-pool median, target FDR 0.2)",
    "7": "Conformal selection versus quality-tilt strength λ, realized FDR / power (fixed threshold r > 0.3)",
    "7b": "Conformal selection versus quality-tilt strength λ, realized FDR / power (relative threshold)",
    "8": "Source of cross-line priors (random splits, 30 repetitions)",
}
WORD_EN = {"细胞系": "Cell line", "移位": "Shift", "设计": "Design", "+ 近邻": "+ Neighbours",
           "+ 跨细胞系": "+ Cross-line", "同左不用细胞数": "Cross-line without own cell count",
           "目标": "Target screen", "先验来源": "Prior source", "SCP 低信度组": "SCP, lowest-reliability third",
           "NCP-xline 低信度组": "NCP-xline, lowest-reliability third", "有信息": "Informative bounds",
           "回顾参照 AUGRC": "Oracle AUGRC", "默认（Weissman 其余 3 个）": "Default (other 3 Weissman screens)",
           "默认（Weissman 4 个）": "Default (4 Weissman screens)"}
# 按正文首次引用的顺序（2026-11-28 加入 C1 一节后）；1、2、6、9 由 extra_tables() 生成
FINAL = {"1": 3, "2": 4, "3": 7, "4": 5, "5": 8, "6b": 10, "7b": 11, "6": 12, "7": 13, "8": 14}
NOTE_EN = ("* X-Atlas/Orion (second laboratory); cross-line priors from the four Weissman-laboratory screens; "
           "batch-matched controls and NTC regression (k = 1).")


def md_to_df(block: str) -> pd.DataFrame:
    rows = [ln for ln in block.splitlines() if ln.startswith("|")]
    cells = [[c.strip() for c in ln.strip("|").split("|")] for ln in rows if not re.match(r"^\|[-|]+\|?$", ln)]
    return pd.DataFrame(cells[1:], columns=cells[0])


def main():
    buf = io.StringIO()
    with redirect_stdout(buf):
        tb.main()
    text = buf.getvalue()
    note = text.split("\n## ")[0].strip()
    for part in text.split("\n## ")[1:]:
        title, body = part.split("\n", 1)
        tag = re.match(r"表 (\w+)：", title).group(1)
        num = FINAL[tag]
        d = OUT / f"supp_table_{num:02d}"
        for sub in ("data", "code", "output"):
            (d / sub).mkdir(parents=True, exist_ok=True)
        (d / "output" / f"table_{tag}.md").write_text(f"## {title}\n\n{note}\n\n{body.strip()}\n")
        md_to_df(body).to_csv(d / "output" / f"table_{tag}.csv", index=False)
        en = md_to_df(body).rename(columns=WORD_EN).replace(WORD_EN)
        en.to_csv(d / "output" / f"table_{tag}_en.csv", index=False)
        (d / "output" / f"table_{tag}_en.md").write_text(
            f"**Supplementary Table {num} | {TITLE_EN[tag]}.**\n\n{en.to_markdown(index=False)}\n\n{NOTE_EN}\n")
        for pat in SOURCES[tag]:
            files = C3.glob(pat) if "*" in pat else [C3 / pat.format(ds) for ds in DS]
            for f in files:
                if f.exists():
                    shutil.copy(f, d / "data" / f.name)
        for f in (HERE / "c3_tables.py", pathlib.Path(__file__)):
            shutil.copy(f, d / "code" / f.name)
        (d / "README.md").write_text(
            f"# Supplementary Table {num}（工作稿 tables.md 中的表 {tag}）\n\n{title}\n\n"
            f"- data/：生成本表所用的分析输出（来自 results/c3/）\n"
            f"- code/：c3_tables.py（解析输出、生成表）与 export_supp_tables.py（拆分导出）\n"
            f"- output/：table_{tag}.md / .csv（中文工作版）；table_{tag}_en.md / _en.csv（英文投稿版）\n"
            f"- 重新生成：在项目根目录运行 `.venv/bin/python -I -B code/analysis/export_supp_tables.py`\n")
        print(f"表 {tag} → Supplementary Table {num}: {len(md_to_df(body))} 行")


def write_extra(num, title, df, sources, code_files, note=""):
    d = OUT / f"supp_table_{num:02d}"
    for sub in ("data", "code", "output"):
        (d / sub).mkdir(parents=True, exist_ok=True)
    df.to_csv(d / "output" / f"table_{num}_en.csv", index=False)
    (d / "output" / f"table_{num}_en.md").write_text(
        f"**Supplementary Table {num} | {title}.**\n\n{df.to_markdown(index=False)}\n\n{note}\n")
    for f in sources:
        shutil.copy(f, d / "data" / pathlib.Path(f).name)
    for f in list(code_files) + [pathlib.Path(__file__)]:
        shutil.copy(f, d / "code" / pathlib.Path(f).name)
    (d / "README.md").write_text(f"# Supplementary Table {num}\n\n{title}\n\n- data/：生成本表所用的分析输出\n"
                                 f"- code/：生成分析输出的脚本与本导出脚本\n- output/：table_{num}_en.md / .csv\n"
                                 f"- 重新生成：`.venv/bin/python -I -B code/analysis/export_supp_tables.py`\n")
    print(f"Supplementary Table {num}: {len(df)} 行")


def extra_tables():
    R = ROOT / "results"
    NAMES = {"k562": "K562", "rpe1": "RPE1", "hepg2": "HepG2", "jurkat": "Jurkat", "hct116": "HCT116*", "hek293t": "HEK293T*"}
    # 1：C1 诊断
    d = pd.read_csv(R / "c1" / "diagnostics.csv")
    d = d[~d.screen.str.contains("Zhu")]  # T 细胞：用 12 个样本的表（含 D1 / D2 静息，数值与 diagnostics.csv 相同）
    z = pd.read_csv(R / "c1" / "zhu_all_samples.csv")
    z = z.assign(screen="CD4+ T " + z.donor + " " + z.cond.map({"Rest": "resting", "Stim8hr": "stim. 8 h", "Stim48hr": "stim. 48 h"}) + " (Zhu)")
    d = pd.concat([d, z], ignore_index=True)
    pct = lambda v: v.map(lambda a: "" if pd.isna(a) else f"{100 * a:.1f}%")  # noqa: E731
    t1 = pd.DataFrame({"Screen": d.screen, "Non-targeting guides": d.n_ntc, "Median cells": d.cells_med,
                       "Median reliability": d.rh_med.round(3), "Fraction ≥ 0.5": pct(d.rh_05),
                       "Spearman with cell number": d.dose.round(2), "First-axis variance share": d.pc1.round(3),
                       "Median after NTC regression": d.rh_c_med.round(3),
                       "Fraction ≥ 0.5 after NTC regression": pct(d.rh_c_05),
                       "Clone-disjoint guides": d.n_cls.map(lambda a: "" if pd.isna(a) else str(int(a))),
                       "Clone-disjoint median": d.rh_cls_med.map(lambda a: "" if pd.isna(a) else f"{a:.3f}"),
                       "Clone-disjoint fraction ≥ 0.5": pct(d.rh_cls_05)})
    write_extra(1, "Split-half reliability of non-targeting guides (true reliability 0) in six cell-line screens and twelve T-cell samples", t1,
                [R / "c1" / "diagnostics.csv", R / "c1" / "diagnostics.txt", R / "c1" / "zhu_all_samples.csv",
                 R / "c1" / "zhu_all_samples.txt", R / "c1" / "c1_zhu_guides.csv"],
                [HERE / "c1_diagnostics.py", HERE / "c1_diag_zhu.py"],
                "Each non-targeting guide (pair) with ≥ 10 cells is treated as a perturbation; leave-one-out control; "
                "Spearman–Brown corrected. X-Atlas screens use batch-matched controls. Clone-disjoint (T cells only): halves are cells "
                "expressing only TRBC2 and cells in which TRBC1 dominates, each with a same-class leave-one-out control; guides with ≥ 5 cells per class.")
    # 2：模拟
    sim = pd.read_csv(ROOT / "checks" / "sim_c1_diagnostics.csv")
    g = sim.groupby(["scenario", "f_axis"], sort=False).mean(numeric_only=True).reset_index()
    t2 = pd.DataFrame({"Mechanism": g.scenario, "Effect energy on axis": g.f_axis, "Median reliability": g.rh_med.round(3),
                       "Fraction ≥ 0.5": (100 * g.rh_05).round(1).astype(str) + "%", "Spearman with cell number": g.dose.round(2),
                       "First-axis variance share": g.pc1.round(3), "Median after NTC regression": g.rh_c_med.round(3),
                       "|cos| estimated vs true axis": g.axis_cos.round(2),
                       "Target bias before → after": g.bias.round(3).astype(str) + " → " + g.bias_c.round(3).astype(str),
                       "Target RMSE before → after": g.rmse.round(3).astype(str) + " → " + g.rmse_c.round(3).astype(str)})
    write_extra(2, "Simulation of split-half reliability inflation and NTC regression (10 repetitions per setting)", t2,
                [ROOT / "checks" / "sim_c1_diagnostics.csv", ROOT / "checks" / "sim_c1_diagnostics.log"],
                [ROOT / "checks" / "sim_c1_diagnostics.py"],
                "iso, isotropic clone effects; axis, clone effects along one direction; Kfix, 5 clones per guide; "
                "Kscale, one clone per 20 cells; mixed, iso-Kfix plus axis-Kscale.")
    # 6：误差定义
    rows = []
    for metric, lab in [("rc", "1 − r_c"), ("mse", "MSE")]:
        for ds in ["k562", "rpe1", "hepg2", "jurkat"]:
            f = R / "c3" / "error_metric" / (f"bounds_{ds}_mse_meff.txt" if metric == "mse" else f"bounds_{ds}_{metric}.txt")
            sec = tb.sections(f)["random"]
            for m in ["SCP", "NCP-xline", "Mondrian-eff", "Oracle-Mond"]:
                v = tb.bound_row(sec, m)
                if v:
                    x = re.search(rf"^{re.escape(m)}\s+\S+\s+\S+ \[[\d.,]+\]\s+(\S+)\s+(\S+)\s+(\S+)", sec, re.M)
                    rows.append({"Error": lab, "Cell line": tb.NAME[ds], "Method": m, "Marginal": v[0],
                                 "Lowest-reliability third": float(x.group(1)), "Middle third": float(x.group(2)),
                                 "Highest-reliability third": float(x.group(3))})
    src = sorted((R / "c3" / "error_metric").glob("bounds_*_rc.txt")) + sorted((R / "c3" / "error_metric").glob("bounds_*_mse_meff.txt"))
    write_extra(6, "Conformal coverage under alternative error definitions (random splits, 30 per screen)", pd.DataFrame(rows),
                src, [HERE / "c3_bounds.py", HERE / "run_error_metric.sh", HERE / "run_items_7_9.sh"],
                "Mondrian-eff, normalized scores calibrated within tertiles of effect size predicted before screening "
                "(computed for MSE only).")
    # 9：跨筛选校准
    gt = pd.read_csv(R / "c3" / "gamma_transfer.csv")
    g = gt.groupby(["cal", "test"], sort=False).agg(cov=("cov", "mean"), low=("cov_low", "mean"), g_star=("g_star", "median"),
                                                   g2=("cov_g2", "mean"), small=("cov_small", "mean"),
                                                   e_cal=("med_e_cal", "mean"), e_test=("med_e_test", "mean")).reset_index()
    nm = {**tb.NAME, "hct116": "HCT116*", "hek293t": "HEK293T*"}
    t9 = pd.DataFrame({"Calibration screen": g.cal.map(nm), "Test screen": g.test.map(nm), "Coverage (direct)": g["cov"].round(2),
                       "Lowest-reliability third": g.low.round(2), "Γ*": g.g_star, "Coverage with Γ = 2": g.g2.round(2),
                       "Coverage after recalibration on 20 perturbations": g.small.round(2),
                       "Median error, calibration / test": g.e_cal.round(2).astype(str) + " / " + g.e_test.round(2).astype(str)})
    write_extra(9, "Transfer of conformal calibration between screens (20 random splits per pair)", t9,
                [R / "c3" / "gamma_transfer.csv", R / "c3" / "gamma_transfer.txt"], [HERE / "c3_gamma_transfer.py"],
                "Γ*, smallest Γ for which marginal coverage ≥ 0.90 (median over splits). Same-screen rows use thirds of one screen.")
    # 15：Norman 组合扰动
    rows, src = [], []
    for design in ("random", "gene"):
        for model in ("mean", "additive", "linear", "gears"):
            for abl in ("none", "norel", "noeff", "noerr"):
                f = R / "norman" / f"c23_{design}_{model}{'' if abl == 'none' else '_' + abl}.txt"
                if not f.exists():
                    continue
                src.append(f)
                txt = f.read_text()
                rho_t = float(re.search(r"组成先验 ([\d.]+)", txt).group(1))
                sel = {k: re.search(rf"^{k}\s+平均 FDP ([\d.]+)\s+功效 ([\d.]+)", txt, re.M).groups() for k in ("model", "comp")}
                for m in ["SCP", "NCP-model", "NCP-comp", "Rob2-comp", "Oracle-Mond",
                          "Pool-SCP", "Pool-NCP-comp", "Pool-Rob2-comp", "Pool-Oracle-Mond"]:
                    if abl != "none" and m not in ("NCP-comp", "Pool-NCP-comp"):
                        continue
                    v = re.search(rf"^{re.escape(m)}\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)", txt, re.M).groups()
                    rows.append({"Split": design, "Model": model, "Priors": {"none": "all", "norel": "without reliability",
                                 "noeff": "without effect size", "noerr": "without component error"}[abl],
                                 "Method": m, "Marginal": float(v[0]), "Lowest-reliability third": float(v[1]),
                                 "Median bound": v[2], "Informative": float(v[3]), "AUGRC": float(v[4]),
                                 "r(predicted, measured reliability)": rho_t,
                                 "Selection FDP / power, model-side": "/".join(sel["model"]) if m == "NCP-comp" else "",
                                 "Selection FDP / power, with priors": "/".join(sel["comp"]) if m == "NCP-comp" else ""})
    write_extra(15, "Conformal bounds and selection on the Norman combinatorial CRISPRa screen (5 folds, 20 within-fold splits each)",
                pd.DataFrame(rows), src + [R / "norman" / "pseudo.txt"],
                [HERE / "norman_c23.py", HERE / "norman_pseudo.py", ROOT / "code" / "data" / "norman_folds.py",
                 ROOT / "code" / "data" / "norman_agg.py", ROOT / "code" / "models" / "gears_norman_cv.py"],
                "Pool-, calibration on the cross-fitted errors of the training pool (about 190 perturbations; no finite-sample "
                "guarantee). Oracle-Mond within folds has too few calibration perturbations per tertile and returns unbounded bounds. "
                "GEARS: 230 of 236 perturbations representable.")
    # 16：化学扰动
    rows, src = [], []
    specs = [("sci-Plex3", "sciplex3", m, ["SCP", "NCP-model", "NCP-prior", "NCP-xline", "Rob2-xline", "Oracle-Mond"],
              ["model", "xline"]) for m in ("mean", "target", "xline")]
    specs += [("Tahoe-100M", "tahoe", m, ["SCP", "NCP-xline", "Oracle-Mond", "GPool-SCP", "GPool-NCP-xline", "GPool-Rob2-xline", "Sub1-SCP", "Sub1-NCP-xline"],
               ["model", "xline", "model-gpool", "xline-gpool"]) for m in ("xline_rep", "xline_same", "mean")]
    for screen, d, model, meths, sels in specs:
        f = R / d / f"c23_{model}.txt"
        src.append(f)
        txt = f.read_text()
        acc = re.search(rf"^{model}\s+(?:\d+\s+)?([\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)", txt, re.M).groups()
        sel = {k: re.search(rf"^{re.escape(k)}\s+平均 FDP ([\d.]+)\s+功效 ([\d.]+)", txt, re.M).groups() for k in sels}
        for m in meths:
            v = re.search(rf"^{re.escape(m)}\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)", txt, re.M).groups()
            rows.append({"Screen": screen, "Model": model, "Median r": float(acc[0]), "ρs(r, replicate reliability)": float(acc[1]),
                         "ρs(r, split-half reliability)": float(acc[2]), "Method": m, "Marginal": float(v[0]),
                         "Lowest-reliability third": float(v[1]), "Median bound": v[2], "Informative": float(v[3]),
                         "AUGRC": float(v[4])})
        for k in sels:
            rows.append({"Screen": screen, "Model": model, "Method": f"selection ({k})",
                         "Selection FDP": float(sel[k][0]), "Selection power": float(sel[k][1])})
    for f in (R / "sciplex3" / "c1.txt", R / "tahoe" / "c1.txt"):
        src.append(f)
    # 17：通用保形基线
    rows17 = []
    for ds in ["k562", "rpe1", "hepg2", "jurkat", "hct116", "hek293t"]:
        txt = (R / "c3" / "v3" / f"bounds_{ds}_linear.txt").read_text().split("### 移位 = random")[1].split("### ")[0]
        for m, lab in [("SCP", "Standard split conformal"), ("NCP-model", "Normalized, model-side difficulty"),
                       ("CQR-model", "Conformalized quantile regression, model-side"), ("Mond-cells", "Mondrian by cell-count tertile"),
                       ("NCP-nocell", "Reliability-aware, pooled (NCP-nocell)"), ("Mond-prior", "Reliability-aware, stratified by prior availability (Mond-prior; primary)"),
                       ("Oracle-Mond", "Oracle: tertiles of measured reliability")]:
            x = re.search(rf"^{re.escape(m)}\s+\S+\s+(\S+) \[[\d.,]+\]\s+(\S+)\s+\S+\s+\S+\s+(\S+)\s+(\S+)\s+\S+\s+(\S+)", txt, re.M)
            rows17.append({"Cell line": NAMES[ds], "Method": lab, "Marginal": float(x.group(1)), "Lowest-reliability third": float(x.group(2)),
                         "Median bound": float(x.group(3)), "Informative": float(x.group(4)), "AUGRC": float(x.group(5))})
    write_extra(17, "Reliability-aware bounds versus generic adaptive conformal methods (random splits, 30 per screen; linear model)",
                pd.DataFrame(rows17), sorted((R / "c3" / "v3").glob("bounds_*_linear.txt")), [HERE / "c3_bounds.py"],
                "Generic methods use only information available to any conformal wrapper (model-side signals, cell count); "
                "they correspond to the quantile-regression and subgroup-conditional variants used by ConfPert and Gallone et al. (2026).")
    # 18、19：审稿修改——先验消融与选择目标（c3_revision.py；6 个筛选 × random / tilt_rho:1.2 × 30 次）
    rows18, rows19 = [], []
    for ds in ["k562", "rpe1", "hepg2", "jurkat", "hct116", "hek293t"]:
        for kind in ["random", "tilt_rho1.2"]:
            c = pd.read_csv(R / "c3" / "revision" / f"{ds}_{kind}.csv")
            se = lambda x: x.std(ddof=1) / np.sqrt(len(x))  # noqa: E731
            for name, g in c[c.group == "ablation"].groupby("name", sort=False):
                s_ = c[(c.group == "ablation_select") & (c.name == name)]
                rows18.append({"Cell line": NAMES[ds], "Shift": kind, "Priors in σ(x)": name, "Marginal": round(g["cov"].mean(), 3),
                               "Lowest-reliability third": round(g.cov_t0.mean(), 3), "MC s.e.": round(se(g.cov_t0), 3),
                               "Informative": round(g["info"].mean(), 2), "AUGRC": round(g.augrc.mean(), 3),
                               "r(predicted, measured reliability)": round(g.r_rho.mean(), 2),
                               "Selection power (target r)": round(s_.power.mean(), 3), "Selection FDP": round(s_.fdp.mean(), 3)})
            for name, g in c[c.group == "select"].groupby("name", sort=False):
                feats, tgt = name.split("|")
                rows19.append({"Cell line": NAMES[ds], "Shift": kind, "Features": feats, "Target": tgt,
                               "FDP": round(g.fdp.mean(), 3), "FDP MC s.e.": round(se(g.fdp), 3),
                               "Power": round(g.power.mean(), 3), "Power MC s.e.": round(se(g.power), 3), "Selected": round(g.n_sel.mean(), 1)})
            for name, g in c[c.group == "overlap"].groupby("name", sort=False):
                feats, what = name.split("|")
                rows19.append({"Cell line": NAMES[ds], "Shift": kind, "Features": feats, "Target": what, "Selected": round(g.value.mean(), 3)})
    lab18 = {"model": "model-side only", "design": "+ design", "rel": "+ reliability priors", "eff": "+ effect-size priors",
             "err": "+ model-error priors", "cells_other": "+ cell number in other screens", "no_err": "all except model error", "all": "all (prospective)"}
    t18 = pd.DataFrame(rows18).replace({"Priors in σ(x)": lab18})
    write_extra(18, "Prior ablations: which prospective priors drive the gains (linear model; 30 splits per shift)", t18,
                sorted((R / "c3" / "revision").glob("*.csv")), [HERE / "c3_revision.py"],
                "All prior sets exclude the target screen's own cell count. MC s.e., Monte Carlo standard error over splits.")
    lab19 = {"r": "r (observed)", "r_mean": "r of the mean baseline", "rc": "centred r_c", "beat": "r_linear − r_mean",
             "dis": "r / √ρ̂ (disattenuated)", "h0->h1": "r on half 0, evaluated on half 1", "h0->h0": "r on half 0",
             "jaccard_lin_mean": "Jaccard(selected, linear vs mean)", "lin_sel_rc_pos": "fraction of selected with r_c > 0",
             "lin_sel_beat_pos": "fraction of selected beating the mean baseline", "all_T_beat_pos": "fraction of all test beating the mean baseline"}
    t19 = pd.DataFrame(rows19).replace({"Target": lab19, "Features": {"model": "model-side", "nocell": "prospective priors"}})
    write_extra(19, "Conformal selection for model-specific targets (linear model and mean baseline; FDR 0.2; 30 splits per shift)", t19,
                sorted((R / "c3" / "revision").glob("*.csv")), [HERE / "c3_revision.py"],
                "Good prediction: target above its training-pool median. Rows with Target = Jaccard / fraction report the value in the Selected column.")
    # 21：不过滤的置信度诊断；22：深度模型复核（审稿修改）
    def txt_table(path):
        lines = [l for l in pathlib.Path(path).read_text().splitlines() if "|" in l and not l.strip().startswith("与原版本")]
        return pd.DataFrame([[c.strip() for c in l.split("|")] for l in lines[1:]])  # 列名由调用方设置
    t21 = txt_table(R / "c2_revision" / "unfiltered.txt")
    t21.columns = ["Cell line", "Filter", "n", "ρs(NN, r)", "partial ρs(NN, r | ρ̂)", "ρs(norm, r)", "ρs(ρ̂, r)", "AUGRC NN / ρ̂ / random"]
    t21["Filter"] = t21["Filter"].replace({"不过滤": "none"})
    write_extra(21, "Confidence diagnostics for the linear model with and without the ρ̂ > 0.1 filter", t21,
                [R / "c2_revision" / "unfiltered.txt"], [HERE / "k562_phase3_minimal.py"])
    t22 = txt_table(R / "deep_revision" / "deep_check.txt")
    t22.columns = ["Version", "n", "Median r", "Median r_c", "ρs(r, ρ̂)", "ρs(confidence, r)", "AUGRC confidence / random"]
    t22["Version"] = t22["Version"].replace({
        "GEARS 原（10 epoch，≤ 50 细胞）": "GEARS, original (10 epochs, ≤ 50 cells per perturbation)",
        "GEARS 默认（20 epoch，≤ 50 细胞）": "GEARS, default 20 epochs, ≤ 50 cells",
        "GEARS 默认（20 epoch，全部细胞）": "GEARS, default 20 epochs, all cells",
        "scGPT 原（MPS，注意力 dropout 0）": "scGPT, original (attention dropout 0, ≤ 10 epochs)",
        "scGPT 官方（注意力 dropout 0.2，15 epoch）": "scGPT, official schedule (attention dropout 0.2, 15 epochs)",
        "scGPT 官方（全部细胞）": "scGPT, official settings, all cells (6 epochs, early stopping)"})
    write_extra(22, "Deep models retrained on fold 0 with default settings (K562, 218–219 test perturbations)", t22,
                [R / "deep_revision" / "deep_check.txt"], [HERE / "deep_check.py", ROOT / "code" / "models" / "scgpt_k562_cv.py",
                                                           ROOT / "code" / "models" / "gears_k562_cv.py"])
    write_extra(16, "Chemical perturbations: accuracy, conformal bounds and selection on sci-Plex3 and Tahoe-100M (5 folds over compounds or drugs, 20 splits each)",
                pd.DataFrame(rows), src,
                [HERE / "sciplex3_c1.py", HERE / "sciplex3_c23.py", HERE / "tahoe_c1.py", HERE / "tahoe_c23.py",
                 ROOT / "code" / "data" / "sciplex3_agg.py", ROOT / "code" / "data" / "tahoe_agg_colab.py"],
                "Reliability is the correlation between replicate wells (Spearman–Brown corrected for sci-Plex3, whose observed response "
                "averages both wells). GPool-, calibration on the training pool with CDF pooling over conditions (Dunn et al. 2023). "
                "Tahoe: 108 drug–dose conditions with two wells; xline_same uses the same well as the observation and is shown as a leakage control.")


def v3_tables():
    """第三版结构新增：20 X-Atlas 全基因组；23 上限图谱；24 试点规模与 FDR 核查；25 锁定检验终点与按先验分层校准。"""
    R = ROOT / "results"
    rows20 = []
    for ds, lab in [("hct116_gw", "HCT116 GW*"), ("hek293t_gw", "HEK293T GW*")]:
        sec = (R / "c3" / "gw" / f"bounds_{ds}.txt").read_text().split("### 移位 = random")[1]
        for m in ["SCP", "NCP-model", "NCP-nocell", "Rob2-nocell", "CQR-nocell", "Oracle-Mond"]:
            v = [x for x in sec.splitlines() if x.split()[:1] == [m]][0].split()
            rows20.append(dict(Screen=lab, Set="all targets", Method=m, Marginal=v[1], **{"Low third": v[4], "High third": v[6]},
                               Informative=v[8], AUGRC=v[10]))
        sub = (R / "c3" / "gw" / f"subset_{ds}_b2500.txt").read_text()
        for thr in ("0.1", "0.2"):
            blk = sub.split(f"### 阈值 ρ̃ > {thr}")[1].split("###")[0]
            for m in ["SCP", "NCP-model", "NCP-nocell", "Rob2-nocell", "CQR-nocell", "Oracle-Mond"]:
                v = [x for x in blk.splitlines() if x.split()[:1] == [m]][0].split()
                rows20.append(dict(Screen=lab, Set=f"triaged ρ̃ > {thr}", Method=m, Marginal=v[1], **{"Low third": v[2], "High third": v[4]},
                                   Informative=v[5], AUGRC=v[7]))
    write_extra(20, "X-Atlas genome-wide screens (all targets that are readout genes): conformal bounds on all targets and on the triaged subsets (30 random splits)",
                pd.DataFrame(rows20), [R / "c3" / "gw" / f for f in ["bounds_hct116_gw.txt", "bounds_hek293t_gw.txt",
                                                                       "subset_hct116_gw_b2500.txt", "subset_hek293t_gw_b2500.txt"]],
                [HERE / "c3_bounds.py", HERE / "c3_gw_subset.py"],
                "All targets: calibration 500, test 400 per split; tertiles over all targets. Triaged: calibration 2,500 and test 2,000 drawn "
                "before triage, tertiles within the triaged test set. Selection results: results/c3/gw/select_rel_*_gw.txt and the subset files.")
    a = pd.read_csv(R / "ceiling" / "atlas.csv")
    a = a.rename(columns={"screen": "Screen", "subset": "Subset", "metric": "Accuracy", "n": "n", "ceil_med": "Median ceiling √ρ̂",
                          "ceil_gt05": "Ceiling > 0.5", "ceil_gt07": "Ceiling > 0.7", "r_med": "Median r (linear)",
                          "r_gt05": "r > 0.5 (linear)", "eta_med": "Median r/√ρ̂ (ρ̂ > 0.1)", "frac_rel": "ρ̂ > 0.1",
                          "above_ceil": "r > √ρ̂ + 0.05", "r_mean_med": "Median r (mean baseline)"})
    a["Subset"] = a["Subset"].replace({"全部": "all", "必需（K562 essential 文库）": "essential (K562 essential library)", "非必需": "non-essential"})
    a["Accuracy"] = a["Accuracy"].replace({"r": "r", "r_c": "centred r_c"})
    write_extra(23, "Accuracy ceiling set by measurement reliability in nine CRISPRi screens", a.round(3),
                [R / "ceiling" / "atlas.csv", R / "ceiling" / "atlas.txt"], [HERE / "ceiling_atlas.py"],
                "Ceiling = √max(ρ̂, 0), the expected correlation of a perfect prediction with the measured response. "
                "Fractions are over all targets of the screen or subset. For centred r_c the ceiling uses the reliability of centred halves.")
    t = pd.read_csv(R / "prospective" / "pilot_scaling.csv")
    cols = {"rho_spearman": "Spearman(ρ̃, ρ̂)", "r_med": "Median r (linear)", "SCP|low": "Low third, standard",
            "Mond-prior|low": "Low third, stratified", "SCP|cov": "Marginal, standard", "Mond-prior|cov": "Marginal, stratified",
            "NCP-nocell|prior": "Complete priors, pooled", "Mond-prior|prior": "Complete priors, stratified",
            "Mond-prior|info": "Informative, stratified", "sel_model|power": "Power, model-side", "sel_nocell|power": "Power, priors"}
    g = t.groupby(["n_B", "n_P"])[list(cols)]
    m, se = g.mean().round(3), g.sem().round(3)
    out = m.astype(str) + " ± " + se.astype(str)
    out = out.rename(columns=cols).reset_index().rename(columns={"n_B": "Calibration", "n_P": "Training pool"})
    f = pd.read_csv(R / "prospective" / "fdp_check.csv")
    fd = f.groupby("n_P").agg(fdp=("nocell|fdp", "mean"), fdp_se=("nocell|fdp", "sem"), power=("nocell|power", "mean"),
                              fdp_m=("model|fdp", "mean"), power_m=("model|power", "mean")).round(3).reset_index()
    note = ("Five repetitions; in each, all cells share one random set of 2,000 test perturbations. FDR from 30 independent splits "
            "per training-pool size (calibration 1,000): " + "; ".join(
                f"training pool {int(x.n_P)}, FDP with priors {x.fdp:.3f} ± {x.fdp_se:.3f}, power {x.power:.3f} "
                f"(model-side FDP {x.fdp_m:.3f}, power {x.power_m:.3f})" for x in fd.itertuples()) + ".")
    write_extra(24, "How many measured perturbations a new screen needs (K562 genome-wide; mean ± s.e. over repetitions)", out,
                [R / "prospective" / "pilot_scaling.csv", R / "prospective" / "fdp_check.csv"],
                [HERE / "pilot_scaling.py", HERE / "fdp_check.py"], note)
    import re
    u = (R / "prospective" / "unblind_k562_gwps.txt").read_text()
    ends = [l for l in u.split("### 预注册终点")[1].splitlines() if l.startswith(("达到", "未达到"))]
    lab = {"P1": "Selection, all targets: FDP ≤ 0.25 and power ≥ 2 × model-side",
           "P2a": "Triaged, lowest-reliability third: coverage ≥ 0.85 and ≥ standard + 0.03",
           "P2b": "Triaged, informative bounds ≥ 0.10", "P3": "Marginal coverage ≥ 0.87 (all and triaged)",
           "P4": "Spearman(ρ̃, ρ̂) ≥ 0.5"}
    rows = []
    for l in ends:
        key = re.search(r"(P\d[ab]?)", l).group(1)
        rows.append(dict(Endpoint=key, Criterion=lab[key], Met="yes" if l.startswith("达到") else "no",
                         Result=l.split("：")[-1].replace("对", "vs").replace("，", "; ").replace("功效", "power").replace("（", " (").replace("）", ")")))
    st = []
    for ds, fn in [("K562 GW (locked split)", "prior_mondrian_k562_gwps_all.txt"), ("HCT116 GW* (10 splits)", "prior_mondrian_hct116_gw_r10_all.txt"),
                   ("HEK293T GW* (10 splits)", "prior_mondrian_hek293t_gw_r10_all.txt")]:
        txt = (R / "prospective" / fn).read_text()
        for tag, sub in [("全部靶点", "all"), ("分诊子集", "triaged")]:
            for line in txt.split(f"### {tag}")[1].split("###")[0].splitlines():
                v = line.split()
                if v and v[0] in ("pooled", "mond"):
                    st.append(dict(Endpoint="stratification (after unblinding)", Criterion=f"{ds}, {sub}, {'pooled' if v[0] == 'pooled' else 'stratified'}",
                                   Met="", Result=f"marginal {v[1]}; complete priors {v[2]}; incomplete priors {v[3]}; informative {v[4]}"))
    write_extra(25, "Locked test on the held-out K562 genome-wide screen: pre-specified endpoints and calibration stratified by prior availability",
                pd.DataFrame(rows + st), [R / "prospective" / "unblind_k562_gwps.txt", R / "prospective" / "prior_mondrian_k562_gwps_all.txt",
                                          R / "prospective" / "prior_mondrian_hct116_gw_r10_all.txt", R / "prospective" / "prior_mondrian_hek293t_gw_r10_all.txt"],
                [HERE / "prospective.py", HERE / "prior_mondrian.py"],
                "Split: training pool 3,074, calibration 1,921, test 2,689 (triaged 1,407). Endpoints P1–P4 were fixed before the data were "
                "downloaded; stratification was chosen after unblinding. Complete priors: gene measured in all source screens of the cross-line priors.")
    # --- Table 26a: cross-experiment validation of √ρ̂ ---
    cx = pd.read_csv(R / "ceiling" / "crossexp.csv")
    cx26 = cx[cx.version == "raw"][["target", "rho_ess", "rho_gw", "expected", "r_cross"]].copy()
    cx26.columns = ["Gene", "Reliability (K562 essential)", "Reliability (K562 GW)", "Expected r_cross = √(ρ̂₁ρ̂₂)", "Observed r_cross"]
    cx26["Part"] = "A: Cross-experiment validation of √ρ̂"
    cx26c = cx[cx.version == "centred"][["target", "rho_ess", "rho_gw", "expected", "r_cross"]].copy()
    cx26c.columns = ["Gene", "Reliability (K562 essential)", "Reliability (K562 GW)", "Expected r_cross = √(ρ̂₁ρ̂₂)", "Observed r_cross"]
    cx26c["Part"] = "A2: Centred (mean response subtracted per screen)"
    # --- Table 26b: four-class analysis + cells-needed ---
    dfs = []
    for fname, screen in [("classes_k562_gw.csv", "K562 GW"), ("classes_hct116_gw.csv", "HCT116 GW*"), ("classes_hek293t_gw.csv", "HEK293T GW*")]:
        t = pd.read_csv(R / "ceiling" / fname)
        t.insert(0, "Screen", screen)
        dfs.append(t)
    cls = pd.concat(dfs, ignore_index=True)
    cls26 = cls[["Screen", "target", "essential", "knockdown", "n_cells", "response", "rho", "rho_top2000", "cells_multiplier"]].copy()
    cls26.columns = ["Screen", "Gene", "Essential (K562 library)", "Knockdown (1 − expm1(pert)/expm1(ctrl))",
                     "Cells", "Detectable response (1% FPR)", "Reliability ρ̂",
                     "Reliability ρ̂ (top-2000 genes)", "Cells multiplier to reach ceiling 0.5"]
    cls26["Part"] = "B: Four-class analysis and cells needed to reach ceiling 0.5"
    table26 = pd.concat([cx26, cx26c, cls26], ignore_index=True)
    write_extra(26, "Cross-experiment validation of the accuracy ceiling √ρ̂ and four-class ceiling atlas (knockdown × detectable response)",
                table26.round(4),
                [R / "ceiling" / "crossexp.csv", R / "ceiling" / "classes_k562_gw.csv",
                 R / "ceiling" / "classes_hct116_gw.csv", R / "ceiling" / "classes_hek293t_gw.csv"],
                [HERE / "ceiling_crossexp.py", HERE / "ceiling_classes.py"],
                "Part A: 1,845 genes shared between K562 essential and K562 genome-wide Replogle 2022 screens. "
                "Expected = √(ρ̂_ess × ρ̂_gw) under the measurement model. Part A2: mean response per screen subtracted before reliability. "
                "Part B: Knockdown = 1 − expm1(perturbed) / expm1(control) from raw log1p CP10K means; nan if target expression too low. "
                "Detectable response: T = n·‖Δ‖² (without target gene) > 99th percentile of non-targeting guide null. "
                "Cells multiplier: Spearman–Brown cells needed to raise ceiling from ρ̂ to 0.25 "
                "(upper bound √0.25 = 0.5); only for responding targets with 0 < ρ̂ < 0.25; nan otherwise.")


if __name__ == "__main__":
    import sys
    if sys.argv[1:] == ["v3"]:
        v3_tables()
    else:
        main()
        extra_tables()
        v3_tables()
