"""
export_fig5.py —— Fig. 5（普适性）的数据：每个筛选 × 模型一行。
列：type（扰动类型）、screen、model、rho_s（准确度与信度的 Spearman）、cov_std / cov_rel（低信度三分之一覆盖：标准 / 信度感知）、
    pow_std / pow_rel（保形选择功效：模型侧 / 加先验）、fdr_rel（加先验选择的实际 FDR）
来源（均为已在正文与补充表中报告的结果文件）
  CRISPRi 单基因（线性）：results/c3/bounds_<ds>_linear.txt（random：SCP / NCP-xline）、select_rel_<ds>_linear.txt（model-conf / xline-conf）、
                          results/<phase3>/per_target.csv（Spearman(r_linear, rho)）
  深度模型（K562）：results/c3/{gears,scgpt}_k562.txt（SCP / NCP-xline；model-conf / xline-conf，阈值 r > 0.3）；ρs 来自 summary.txt
  CRISPRa 组合（Norman）：results/norman/c23_<design>_<model>.txt（跨折合并：Pool-SCP / Pool-NCP-comp；model / comp）
  化学：results/sciplex3/c23_<model>.txt（SCP / NCP-xline；model / xline）；results/tahoe/c23_<model>.txt（GPool-SCP / GPool-NCP-xline；
        model-gpool / xline-gpool）；ρs 为与两孔信度
运行：.venv/bin/python -I -B code/figures/export_fig5.py → results/figures_r/fig5/data/fig5_summary.csv
"""
import pathlib
import re

import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[2]
R = ROOT / "results"
OUT = R / "figures_r" / "fig5" / "data" / "fig5_summary.csv"
PH3 = {"k562": "k562_phase3", "rpe1": "phase3_rpe1", "hepg2": "phase3_hepg2", "jurkat": "phase3_jurkat",
       "hct116": "phase3_xatlas_hct116", "hek293t": "phase3_xatlas_hek293t"}
NAME = {"k562": "K562", "rpe1": "RPE1", "hepg2": "HepG2", "jurkat": "Jurkat", "hct116": "HCT116*", "hek293t": "HEK293T*"}


def section(txt, kind="random"):
    m = re.search(rf"### 移位 = {kind}.*?(?=\n### |\Z)", txt, re.S)
    return m.group(0) if m else txt


def low(txt, method, col):
    """方法行的第 col 个数值列（col 从 0 计）。"""
    m = re.search(rf"^{re.escape(method)}\s+(.*)$", txt, re.M)
    nums = re.findall(r"-?[\d.]+|inf", m.group(1).replace("[", " ").replace("]", " ").replace(",", " "))
    return float(nums[col])


def sel(txt, key):
    m = re.search(rf"^{re.escape(key)}\s+平均 FDP ([\d.]+)\s+功效 ([\d.]+)", txt, re.M)
    if m:
        return float(m.group(1)), float(m.group(2))
    m = re.search(rf"^{re.escape(key)}\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)", txt, re.M)
    return float(m.group(1)), float(m.group(3))


def rho_line(txt, model, col):
    """c23 文件模型表：模型行的第 col 个数值（从 0 计）= ρs(r, 信度)。"""
    m = re.search(rf"^{model}\s+(.*)$", txt, re.M)
    return float(m.group(1).split()[col])


def main():
    rows = []
    for ds in PH3:
        b = section((R / "c3" / "v2" / f"bounds_{ds}_linear.txt").read_text())  # 审稿修改：严格前瞻（nocell）
        s = section((R / "c3" / "v2" / f"select_rel_{ds}_linear.txt").read_text())
        pt = pd.read_csv(R / PH3[ds] / "per_target.csv")
        rows.append(dict(type="CRISPRi, single gene", screen=NAME[ds], model="Linear",
                         rho_s=pt.r_linear.corr(pt.rho, method="spearman"),
                         cov_std=low(b, "SCP", 4), cov_rel=low(b, "NCP-nocell", 4),
                         pow_std=sel(s, "model-conf")[1], pow_rel=sel(s, "nocell-conf")[1], fdr_rel=sel(s, "nocell-conf")[0],
                         guarantee="finite-sample"))
    for model, f, rs in [("GEARS", "gears_k562.txt", 0.62), ("scGPT", "scgpt_k562.txt", 0.58)]:
        t = (R / "c3" / f).read_text()
        rows.append(dict(type="CRISPRi, single gene", screen="K562", model=model, rho_s=rs,
                         cov_std=low(t, "SCP", 1), cov_rel=low(t, "NCP-xline", 1),
                         pow_std=sel(t, "model-conf")[1], pow_rel=sel(t, "xline-conf")[1], fdr_rel=sel(t, "xline-conf")[0],
                         guarantee="finite-sample"))
    for design in ("random", "gene"):
        for model in ("mean", "additive", "linear", "gears"):
            t = (R / "norman" / f"c23_{design}_{model}.txt").read_text()
            rows.append(dict(type="CRISPRa, combinatorial", screen=f"Norman ({design} split)", model=model.capitalize() if model != "gears" else "GEARS",
                             rho_s=rho_line(t, model, 4), cov_std=low(t, "Pool-SCP", 1), cov_rel=low(t, "Pool-NCP-comp", 1),
                             pow_std=sel(t, "model")[1], pow_rel=sel(t, "comp")[1], fdr_rel=sel(t, "comp")[0],
                             guarantee="none (training-pool calibration)"))
    for model, lab in [("mean", "Mean"), ("target", "Same target"), ("xline", "Other lines")]:
        t = (R / "sciplex3" / f"c23_{model}.txt").read_text()
        rows.append(dict(type="Chemical", screen="sci-Plex3", model=lab, rho_s=rho_line(t, model, 2),
                         cov_std=low(t, "SCP", 1), cov_rel=low(t, "NCP-xline", 1),
                         pow_std=sel(t, "model")[1], pow_rel=sel(t, "xline")[1], fdr_rel=sel(t, "xline")[0],
                         guarantee="finite-sample"))
    for model, lab in [("mean", "Mean"), ("xline_rep", "Other lines")]:
        t = (R / "tahoe" / f"c23_{model}.txt").read_text()
        rows.append(dict(type="Chemical", screen="Tahoe-100M", model=lab, rho_s=rho_line(t, model, 1),
                         cov_std=low(t, "GPool-SCP", 1), cov_rel=low(t, "GPool-NCP-xline", 1),
                         pow_std=sel(t, "model-gpool")[1], pow_rel=sel(t, "xline-gpool")[1], fdr_rel=sel(t, "xline-gpool")[0],
                         guarantee="asymptotic (grouped pooling)"))
    df = pd.DataFrame(rows)
    df.to_csv(OUT, index=False)
    print(df.round(3).to_string())


if __name__ == "__main__":
    main()
