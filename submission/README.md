# Route1 submission package

Manuscript: "Measurement-reliability ceilings govern and calibrate single-cell perturbation-response predictions"
Author: Kai Guo (Department of Neurology, University of Michigan, 109 Zina Pitcher Place, Ann Arbor, MI 48109, USA; e-mail: kaiguo@umich.edu)
Target: Nature Methods (Article). Updated 2026-12-24.

## Layout

- `manuscript/manuscript.md` — full text (title, abstract ≤ 150 words, body ≤ 5,000 words Intro–Discussion, Methods, References 1–38, figure legends)
- `manuscript/manuscript.docx` — Word version built with pandoc from `manuscript.md`
- `manuscript/build/manuscript.pdf` — PDF built from `manuscript.md` (with `tpl_final.tex` title banner)
- `manuscript/cover_letter.md` — cover letter
- `supplementary/` — Supplementary Tables 1–26 (compact Markdown, zero raw `nan` cells, zero Chinese characters), Supplementary Data 1–2 (`SuppData_01_crossexp_ceiling.tsv.gz`, `SuppData_02_gw_ceiling_atlas.tsv.gz`), `legends.md`, `supp_note_1.md` (K562 GW locked-protocol test), `supp_note_2.md` (deep/nonlinear models, STATE 4-line & K562/RPE1 single-cell distributional metrics, and other perturbation types), `supp_note_3.md` (publicly timestamped pre-registered validation on primary human CD4+ T cells)
- `figures/` — flat 600-dpi upload files: `Fig1`–`Fig5` and `EDFig1`–`EDFig5` (Extended Data Figures 1–5; zero duplicate figure numbers), each in PDF, SVG, and PNG

## Figure to source folder map

| Figure | Upload files | Source R script |
|---|---|---|
| Fig. 1 | `figures/Fig1.{pdf,svg,png}` | `results/figures_r/fig_ceiling/code/fig_ceiling.R` |
| Fig. 2 | `figures/Fig2.{pdf,svg,png}` | `results/figures_r/fig2/code/fig2.R` |
| Fig. 3 | `figures/Fig3.{pdf,svg,png}` | `results/figures_r/fig4/code/fig4.R` |
| Fig. 4 | `figures/Fig4.{pdf,svg,png}` | `results/figures_r/fig_locked/code/fig_locked.R` |
| Fig. 5 | `figures/Fig5.{pdf,svg,png}` | `results/figures_r/fig5/code/fig5.R` |
| Extended Data Fig. 1 | `figures/EDFig1.{pdf,svg,png}` | `results/figures_r/ed1/code/ed1.R` |
| Extended Data Fig. 2 | `figures/EDFig2.{pdf,svg,png}` | `results/figures_r/fig3/code/fig3.R` |
| Extended Data Fig. 3 | `figures/EDFig3.{pdf,svg,png}` | `results/figures_r/ed2/code/ed2.R` |
| Extended Data Fig. 4 | `figures/EDFig4.{pdf,svg,png}` | `results/figures_r/ed3/code/ed3.R` |
| Extended Data Fig. 5 | `figures/EDFig5.{pdf,svg,png}` | `results/figures_r/ed4/code/ed4.R` |

## Public code & pre-registration

- Analysis code & pre-registered protocols: https://github.com/guokai8/route1 (pre-unblinding T-cell commit archived in `supp_note_3.md`)
- Python package `relconf` v0.5.0: https://github.com/guokai8/relconf (tag `v0.5.0`, MIT licence, 27/27 pytest passing)
