# Route1 submission package

Manuscript: "Predicting which perturbation-response model predictions are reliable using measurement-quality calibration"
Target: Nature Methods (Article). Updated 2026-12-23.

## Layout

- `manuscript/manuscript.md` — full text (title, abstract ≤ 150 words, body ≤ 5,000 words Intro–Discussion, Methods, References 1–37, figure legends)
- `manuscript/manuscript.docx` — Word version built with pandoc from `manuscript.md`
- `manuscript/build/manuscript.pdf` — PDF built from `manuscript.md`
- `manuscript/cover_letter.md` — cover letter
- `supplementary/` — Supplementary Tables 1–26 (compact Markdown, zero raw `nan` cells), Supplementary Data 1–2 (`SuppData_01_crossexp_ceiling.tsv.gz`, `SuppData_02_gw_ceiling_atlas.tsv.gz`), `legends.md`, `supp_note_1.md` (K562 GW locked-protocol test), `supp_note_2.md` (deep/nonlinear models and other perturbation types), `supp_note_3.md` (publicly timestamped pre-registered validation on primary human CD4+ T cells, GitHub commit `50ca2f6`)
- `figures/` — flat copies for upload: `Fig1`–`Fig5` and `EDFig1`–`EDFig5` (Extended Data Figures 1–5; zero duplicate figure numbers), each in PDF, SVG, and PNG (600 dpi)

## Figure to source folder map

| Figure | Submission folder | Source R script |
|---|---|---|
| Fig. 1 | `figures/Fig1` | `results/figures_r/fig_ceiling/code/fig_ceiling.R` |
| Fig. 2 | `figures/Fig2` | `results/figures_r/fig2/code/fig2.R` |
| Fig. 3 | `figures/Fig3` | `results/figures_r/fig4/code/fig4.R` |
| Fig. 4 | `figures/Fig4` | `results/figures_r/fig_locked/code/fig_locked.R` |
| Fig. 5 | `figures/Fig5` | `results/figures_r/fig5/code/fig5.R` |
| Extended Data Fig. 1 | `figures/EDFig1` | `results/figures_r/ed1/code/ed1.R` |
| Extended Data Fig. 2 | `figures/EDFig2` | `results/figures_r/fig3/code/fig3.R` |
| Extended Data Fig. 3 | `figures/EDFig3` | `results/figures_r/ed2/code/ed2.R` |
| Extended Data Fig. 4 | `figures/EDFig4` | `results/figures_r/ed3/code/ed3.R` |
| Extended Data Fig. 5 | `figures/EDFig5` | `results/figures_r/ed4/code/ed4.R` |

## Public code & pre-registration

- Analysis code & pre-registered protocols: https://github.com/guokai8/route1 (pre-unblinding T-cell commit: `50ca2f6552d1f202fa0bdeaf8ab556acc006858e`)
- Python package `relconf` v0.5.0: https://github.com/guokai8/relconf (tag `v0.5.0`, 27/27 pytest passing)
