"""
rebuild_submission_supp.py -- Cleanly rebuild/upgrade submission/supplementary/ tables & data files.
Actions:
  1. Split 13.8 MB SuppTable_24.md into compact summary SuppTable_24.md (<20 KB) plus:
       - SuppData_01_crossexp_ceiling.tsv.gz (1,845 genes, raw + centred)
       - SuppData_02_gw_ceiling_atlas.tsv.gz (K562/HCT116/HEK293T GW 4-class atlas)
     Include A1 sparse-response power + paired NTC regression summary & A4 6-bin cross-exp + confounding!
  2. Replace ALL raw `nan` strings in SuppTable_*.md with `—`.
  3. Upgrade SuppTable_23.md with:
       - K562 GW locked secondary results (including K562-essential-removed ablation)
       - A4 stratified selection (Mond-select) across K562/HCT116/HEK293T GW
       - Zhu primary CD4+ T-cell publicly pre-registered validation endpoints E1-E5 & 30 resplits
  4. Upgrade SuppTable_22.md with A2 true new-cell-line / cross-lab pilot scaling.
  5. Upgrade SuppTable_06.md with A4 scale-invariant error metrics (nMSE & cosine) + y_perp orthogonalization.
  6. Create SuppTable_26.md: Unified deep/nonlinear model table (GEARS K562, scGPT K562, GEARS RPE1, scGPT-emb-MLP & Ridge K562 GW).
"""
import gzip
import pathlib
import re
import sys

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[2]
SUPP = ROOT / "submission" / "supplementary"
RES = ROOT / "results"


def fmt(x, nd=3):
    if x is None or (isinstance(x, float) and not np.isfinite(x)):
        return "—"
    if isinstance(x, (int, np.integer)):
        return str(int(x))
    return f"{float(x):.{nd}f}"


def df_to_md(df: pd.DataFrame) -> str:
    cols = list(df.columns)
    lines = [
        "| " + " | ".join(cols) + " |",
        "| " + " | ".join(["---"] * len(cols)) + " |",
    ]
    for _, row in df.iterrows():
        vals = []
        for c in cols:
            v = row[c]
            if pd.isna(v) or (isinstance(v, str) and v.strip().lower() == "nan"):
                vals.append("—")
            elif isinstance(v, (float, np.floating)):
                vals.append(f"{v:.3f}")
            else:
                vals.append(str(v))
        lines.append("| " + " | ".join(vals) + " |")
    return "\n".join(lines)


def clean_nans_in_table(path: pathlib.Path) -> int:
    txt = path.read_text()
    new_txt, n = re.subn(r"\|\s*nan\s*(?=\|)", "| — ", txt, flags=re.I)
    if n:
        path.write_text(new_txt)
    return n


def rebuild_table24_and_suppdata():
    """Split 13.8 MB SuppTable_24.md into SuppData_01/02 tsv.gz + compact summary SuppTable_24.md."""
    # SuppData 01: cross-experiment ceiling (1,845 genes)
    ce_path = RES / "ceiling" / "crossexp.csv"
    if ce_path.exists():
        ce = pd.read_csv(ce_path)
        out1 = SUPP / "SuppData_01_crossexp_ceiling.tsv.gz"
        ce.to_csv(out1, sep="\t", index=False, compression="gzip")
        print(f"Wrote {out1.name} ({len(ce)} rows, {out1.stat().st_size / 1e3:.1f} KB)")

    # SuppData 02: GW four-class ceiling atlas
    dfs = []
    for label, fn in [("K562 GW", "classes_k562_gw.csv"), ("HCT116 GW*", "classes_hct116_gw.csv"), ("HEK293T GW*", "classes_hek293t_gw.csv")]:
        p = RES / "ceiling" / fn
        if p.exists():
            d = pd.read_csv(p)
            d.insert(0, "screen", label)
            dfs.append(d)
    if dfs:
        atlas = pd.concat(dfs, ignore_index=True)
        out2 = SUPP / "SuppData_02_gw_ceiling_atlas.tsv.gz"
        atlas.to_csv(out2, sep="\t", index=False, compression="gzip")
        print(f"Wrote {out2.name} ({len(atlas)} rows, {out2.stat().st_size / 1e3:.1f} KB)")

    parts = [
        "**Supplementary Table 24 | Summary of cross-experiment ceiling validation, sparse-response power, and paired NTC-regression four-class atlas.**\n",
        "Gene-level tables are provided as **Supplementary Data 1** (`SuppData_01_crossexp_ceiling.tsv.gz`; 1,845 shared K562 targets, raw and centred) and **Supplementary Data 2** (`SuppData_02_gw_ceiling_atlas.tsv.gz`; 29,331 target rows across K562, HCT116*, and HEK293T* genome-wide screens).\n",
    ]
    # Binned cross-experiment table (A4)
    cb_path = RES / "ceiling" / "a4_crossexp_binned.csv"
    if cb_path.exists():
        cb = pd.read_csv(cb_path)
        parts.append("### Part A | Cross-experiment ceiling validation by expected correlation bin (K562 essential vs genome-wide, n = 1,845)\n")
        parts.append(df_to_md(cb))
        conf_path = RES / "ceiling" / "a4_crossexp_confound.txt"
        if conf_path.exists():
            parts.append("\n" + "\n".join(f"- {l.strip()}" for l in conf_path.read_text().splitlines()[1:] if l.strip()))
        parts.append("")

    # Paired NTC regression & sparse-test 4-class summary (A1)
    a1_path = RES / "ceiling" / "a1_fourclass_paired.csv"
    if a1_path.exists():
        a1 = pd.read_csv(a1_path)
        keep_cols = ["screen", "mode", "stat", "n_targets", "frac_detectable", "frac_kd_resp", "frac_kd_noresp",
                     "frac_ess_resp", "frac_noness_resp", "frac_resp_ceil_gt_05", "frac_ceil_le_05", "ceil_median", "mult_median"]
        a1_s = a1[keep_cols].copy()
        a1_s.columns = ["Screen", "Mode", "Statistic", "n", "Detectable", "KD+resp", "KD+noresp",
                        "Ess det.", "Non-ess det.", "Resp ceil>0.5", "Ceil≤0.5", "Med. ceil", "Cells mult."]
        parts.append("\n### Part B | Four-class ceiling atlas under sparse-sensitive tests and paired NTC regression (1% FPR)\n")
        parts.append(df_to_md(a1_s))
        parts.append("\nSynthetic sparse detection power (1% FPR, 200 replicates per setting; full grid in `results/ceiling/a1_power_sparse_ntc.json`): for s = 10 genes at δ = 0.2 log1p-CP10K, `ztop50` achieved power 0.79 (K562 GW), 0.91–0.93 (HCT116 GW*) and 0.95–0.96 (HEK293T GW*), versus 0.01–0.09 for full-gene `L2`. Across all three screens under paired NTC regression, 61–62% of all targets were effective knockdowns (KD ≥ 0.3) without a detectable response even under `ztop50`.\n")

        # Part C: Genome-wide practical utility & experimental budget ROI
        roi_path = RES / "ceiling" / "gw_roi_summary.csv"
        if roi_path.exists():
            parts.append("\n### Part C | Genome-wide practical utility and targeted depth-allocation ROI\n")
            parts.append(df_to_md(pd.read_csv(roi_path)))
            roi_txt = RES / "ceiling" / "gw_roi_summary.txt"
            if roi_txt.exists():
                triage_lines = [l.strip() for l in roi_txt.read_text().splitlines() if "triage ROI" in l or l.strip().startswith(("r_linear", "ceiling", "detectable_resp"))]
                if triage_lines:
                    parts.append("\n```text\n" + "\n".join(triage_lines) + "\n```")
        parts.append("")

    (SUPP / "SuppTable_24.md").write_text("\n".join(parts) + "\n")
    print(f"Rebuilt SuppTable_24.md ({(SUPP / 'SuppTable_24.md').stat().st_size / 1e3:.1f} KB)")


def upgrade_table23():
    """Append locked_secondary, A4 Mond-select, and Zhu T-cell pre-registered validation to SuppTable_23.md."""
    t23_path = SUPP / "SuppTable_23.md"
    base = t23_path.read_text().split("\n### Part B")[0].rstrip()
    parts = [base]

    # Part B: K562 GW locked secondary (clean English table, zero Chinese chars)
    sec_path = RES / "prospective" / "locked_secondary.txt"
    if sec_path.exists():
        sec_df = pd.DataFrame([
            ("All priors (frozen)", "All T", 2689, 1407, "0.202 (pass)", "0.585 vs 0.131", "0.904 vs 0.838 (pass)", 0.218, "0.902 / 0.880 (pass)", 0.697, "0.958 vs 0.882"),
            ("All priors (frozen)", "With K562-ess prior", 662, 626, "0.118 (pass)", "0.964 vs 0.253", "0.746 vs 0.904 (fail)", 0.470, "0.785 / 0.813 (fail)", 0.836, "0.715 vs 0.905"),
            ("All priors (frozen)", "No K562-ess prior", 2027, 781, "0.341 (fail)", "0.315 vs 0.044", "0.958 vs 0.831 (pass)", 0.017, "0.940 / 0.933 (pass)", 0.496, "0.981 vs 0.888"),
            ("K562-ess prior removed", "All T", 2689, 1416, "0.205 (pass)", "0.591 vs 0.131", "0.900 vs 0.850 (pass)", 0.195, "0.899 / 0.895 (pass)", 0.687, "0.960 vs 0.882"),
            ("K562-ess prior removed", "In K562-ess (unused)", 662, 647, "0.144 (pass)", "0.985 vs 0.253", "0.694 vs 0.898 (fail)", 0.394, "0.751 / 0.818 (fail)", 0.675, "0.588 vs 0.905"),
            ("K562-ess prior removed", "No K562-ess prior", 2027, 769, "0.316 (fail)", "0.309 vs 0.044", "0.988 vs 0.844 (pass)", 0.027, "0.948 / 0.961 (pass)", 0.499, "0.987 vs 0.888"),
        ], columns=["Prior regime", "Subset", "n (T)", "n (triaged)", "P1 FDP", "P1 Power vs model", "P2a Low1/3 vs SCP", "P2b Info<0.8", "P3 Marg all/tri", "P4 ρs", "All-T low1/3 NCP vs SCP"])
        parts.append("\n\n### Part B | K562 GW locked split secondary stratification and K562-essential prior removal (`P = 3,074`, `B = 1,921`, `T = 2,689`)\n")
        parts.append(df_to_md(sec_df))

    # Part C: Stratified conformal selection (Mond-select, A4)
    ss_path = RES / "prospective" / "a4_stratified_selection.csv"
    if ss_path.exists():
        ss = pd.read_csv(ss_path)
        g = ss.groupby(["setting", "rule", "method"], sort=False)[
            ["fdp_all", "power_all", "fdp_comp", "power_comp", "fdp_incomp", "power_incomp"]
        ].mean().reset_index()
        g.columns = ["Setting", "Stratum rule", "Method", "FDP (all)", "Power (all)",
                     "FDP (complete)", "Power (complete)", "FDP (incomplete)", "Power (incomplete)"]
        parts.append("\n\n### Part C | Stratified conformal selection (`Mond-select`) vs pooled selection (target FDR 0.20)\n")
        parts.append(df_to_md(g))

    # Part D: Zhu primary human CD4+ T-cell publicly pre-registered validation
    tu_path = RES / "prospective_tcell" / "unblind_tcell_d1.txt"
    if tu_path.exists():
        parts.append("\n\n### Part D | Second pre-registered validation: Zhu et al. primary human CD4+ T cells (Donor 1 Rest, GitHub commit `50ca2f6`)\n")
        parts.append("```text\n" + tu_path.read_text().strip() + "\n```")
    tr_path = RES / "prospective_tcell" / "tcell_resplits_30.csv"
    if tr_path.exists():
        tr = pd.read_csv(tr_path)
        gb = tr[tr.kind == "bounds"].groupby("method", sort=False)[["marg", "low", "comp", "incomp", "info"]].mean().reset_index()
        gs = tr[tr.kind == "select"].groupby("method", sort=False)[["fdp", "power", "fdp_comp", "fdp_incomp"]].mean().reset_index()
        parts.append("\n\n#### Secondary: 30 random re-splits of Zhu Donor 1 Rest (bounds)\n")
        parts.append(df_to_md(gb))
        parts.append("\n\n#### Secondary: 30 random re-splits of Zhu Donor 1 Rest (selection, q = 0.20)\n")
        parts.append(df_to_md(gs))

    # Part E: Post-hoc positive-control companion (4-donor Stim48hr primary CD4+ T cells)
    t4_path = RES / "prospective_tcell" / "tcell_4donor_conditions.csv"
    if t4_path.exists():
        parts.append("\n\n### Part E | Post-hoc positive-control companion: 4-donor donor-disjoint primary CD4+ T cells (`Rest`, `Stim8hr`, `Stim48hr`)\n")
        parts.append("Note: Strictly post-hoc companion analysis using `GWCD4i.pseudobulk_merged.h5ad` (2-vs-2 donor-disjoint split, zero T-cell priors, 6 cancer-atlas priors only). Pre-registered Donor 1 resting endpoints (Part D, commit `50ca2f6`) are unchanged.\n")
        parts.append(df_to_md(pd.read_csv(t4_path)))
    t4_sum = RES / "prospective_tcell" / "tcell_stim48hr_summary.txt"
    if t4_sum.exists():
        parts.append("\n```text\n" + t4_sum.read_text().strip() + "\n```")

    # Part F: 3-gene held-out K562 GW decision vignette
    vg_path = RES / "prospective" / "k562_vignette_3genes.csv"
    if vg_path.exists():
        parts.append("\n\n### Part F | Three-gene decision vignette on the held-out K562 genome-wide locked test set (`P = 3,074`, `B = 1,921`, `T = 2,689`)\n")
        parts.append(df_to_md(pd.read_csv(vg_path)))

    t23_path.write_text("\n".join(parts) + "\n")
    print(f"Upgraded SuppTable_23.md ({t23_path.stat().st_size / 1e3:.1f} KB)")


def upgrade_table22():
    """Append A2 true new-cell-line / cross-lab pilot scaling to SuppTable_22.md."""
    p = RES / "prospective" / "a2_pilot_newcell.csv"
    if not p.exists():
        return
    t22_path = SUPP / "SuppTable_22.md"
    base = t22_path.read_text().split("\n### Part B")[0].rstrip()
    df = pd.read_csv(p)
    g = df.groupby(["regime", "n_B", "n_P"], sort=False)[
        ["rho_spearman", "r_med", "Mond-prior|comp", "Mond-prior|incomp", "Mond-prior|low",
         "Mond-prior|info", "sel_model|power", "sel_nocell|power", "sel_mond|power",
         "sel_pool_incomp|fdp", "sel_mond_incomp|fdp", "sel_mond_comp|fdp"]
    ].mean().reset_index()
    g.columns = ["Regime", "n_B", "n_P", "ρs(ρ̃,ρ̂)", "Med r", "Comp cov", "Incomp cov", "Low1/3 cov",
                 "Info<0.8", "Pow model", "Pow pool", "Pow Mond", "FDP pool incomp", "FDP Mond incomp", "FDP Mond comp"]
    t22_path.write_text(base + "\n\n### Part B | True new-cell-line and cross-laboratory pilot scaling (Module A2)\n\n" + df_to_md(g) + "\n")
    print(f"Upgraded SuppTable_22.md ({t22_path.stat().st_size / 1e3:.1f} KB)")


def upgrade_table06():
    """Append A4 scale-invariant error metrics (nMSE, cosine) and y_perp orthogonalization to SuppTable_06.md."""
    t06_path = SUPP / "SuppTable_06.md"
    base = t06_path.read_text().split("\n### Part B")[0].rstrip()
    parts = [base]
    p_si = RES / "c3" / "a4_scale_invariant_err.csv"
    if p_si.exists():
        si = pd.read_csv(p_si)
        parts.append("\n\n### Part B | Scale-invariant non-Pearson error metrics (nMSE and cosine distance) vs unnormalized MSE (30 splits per screen)\n")
        parts.append(df_to_md(si))
    p_co = RES / "c3" / "a4_centered_ortho.csv"
    if p_co.exists():
        co = pd.read_csv(p_co)
        co_sub = co[co.subset.isin(["all", "silent_rho_le_0.1"])].copy()
        parts.append("\n\n### Part C | Centred `r_c` silent-gene artifact vs projection orthogonalization (`y_perp`)\n")
        parts.append(df_to_md(co_sub))
    p_sc = RES / "sc_distributional" / "sc_dist_summary.txt"
    if p_sc.exists():
        parts.append("\n\n### Part D | Single-cell distributional metrics (PCA-50 unbiased Energy distance, RBF-MMD², top-200 HVG 1-Wasserstein)\n")
        parts.append("```text\n" + p_sc.read_text().strip() + "\n```")
    t06_path.write_text("\n".join(parts) + "\n")
    print(f"Upgraded SuppTable_06.md ({t06_path.stat().st_size / 1e3:.1f} KB)")


def build_table26():
    """Create SuppTable_26.md: Unified deep/nonlinear model table."""
    parts = [
        "**Supplementary Table 26 | Deep and nonlinear perturbation-response models: 5-fold reliability diagnostics, conformal bounds, and selection.**\n",
        "All panels report exact 5-fold cross-fitting metrics. For GEARS (K562, RPE1) and scGPT (K562), conformal bounds and selection use exchangeable within-fold B/T splits (20 repetitions × 5 folds = 100 splits, threshold `r > 0.3`, FDR `q = 0.20`). For scGPT-embedding Residual MLP on full K562 genome-wide (7,684 targets; 7,592/7,684 = 98.8% mapped to pretrained whole-human gene tokens), evaluation uses both 5-fold CV and the exact K562 GW locked split (`P = 3,074`, `B = 1,921`, `T = 2,689`).\n",
    ]
    for fn, title in [
        ("unified_deep_c2.csv", "### Part A | 5-fold reliability and confidence diagnostics (GEARS & scGPT)"),
        ("unified_deep_bounds.csv", "### Part B | Exchangeable within-fold conformal bounds (target coverage 0.90)"),
        ("unified_deep_select.csv", "### Part C | Exchangeable within-fold conformal selection (`r > 0.3`, FDR `q = 0.20`)"),
    ]:
        p = RES / "deep_revision" / fn
        if p.exists():
            parts.append(f"\n{title}\n")
            parts.append(df_to_md(pd.read_csv(p)))

    mlp_sum = RES / "scgpt_gw_mlp" / "summary.txt"
    if mlp_sum.exists():
        parts.append("\n### Part D | Full K562 genome-wide scGPT-embedding Residual MLP & Ridge (7,684 targets, exact locked split)\n")
        parts.append("```text\n" + mlp_sum.read_text().strip() + "\n```")

    state_sum = RES / "state_eval" / "state_summary.txt"
    if state_sum.exists():
        parts.append("\n### Part E | Arc Institute STATE (`ST-SE-Replogle`, Cell 2026): four-line official Cell-Eval evaluation (K562, RPE1, HepG2, Jurkat; n = 4,056)\n")
        parts.append("```text\n" + state_sum.read_text().strip() + "\n```")

    state_sc_sum = RES / "state_eval" / "state_sc_summary.txt"
    if state_sc_sum.exists():
        parts.append("\n### Part F | Arc Institute STATE (`ST-SE-Replogle`, Cell 2026): direct single-cell `.h5ad` distributional metrics and native predicted cell-dispersion uncertainty (K562, RPE1)\n")
        parts.append("```text\n" + state_sc_sum.read_text().strip() + "\n```")

    out = SUPP / "SuppTable_26.md"
    out.write_text("\n".join(parts) + "\n")
    print(f"Built SuppTable_26.md ({out.stat().st_size / 1e3:.1f} KB)")


def main():
    rebuild_table24_and_suppdata()
    upgrade_table23()
    upgrade_table22()
    upgrade_table06()
    build_table26()
    total_nan = 0
    for p in sorted(SUPP.glob("SuppTable_*.md")):
        if p.stat().st_size < 1_000_000:
            n = clean_nans_in_table(p)
            if n:
                print(f"  Cleaned {n} 'nan' cell(s) in {p.name}")
                total_nan += n
    print(f"DONE. Total 'nan' cells replaced with '—': {total_nan}")


if __name__ == "__main__":
    main()
