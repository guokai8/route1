# Pre-registered held-out validation v2: stratified reliability calibration and selection on primary human CD4+ T cells (Zhu et al. 2026)

Version 1.0, 23 December 2026. Author: Kai Guo (GitHub: guokai8).

## 1. Status of data access at registration

At registration, the analyst has inspected only the file schema of `data/zhu2026/extract/D1_Rest_agg.npz` and `D2_Rest_agg.npz` (array shapes, gene-panel size, guide-type counts, TRBC cell counts, and gene-symbol overlap with the cancer-cell-line prior tables). No perturbation response vector, clone-disjoint target reliability, prediction-model accuracy, error bound, or selection metric has been computed on either donor before freezing this protocol and its SHA-256 manifest (`prereg/MANIFEST_v2_tcell.sha256`).

The two methods tested prospectively here—calibration stratified by prior availability (`Mond-prior`) and conformal selection stratified by prior availability (`Mond-select`)—were developed after unblinding the K562 genome-wide screen and have never been tested on primary human T cells.

## 2. Scientific question

Do reliability-aware conformal error bounds (`Mond-prior`) and conformal selection (`Mond-select`), both stratified by pre-measurement cross-atlas prior availability, deliver valid stratum-level coverage and FDR control on an untouched non-cancer biological system—primary human CD4+ T cells—using only cancer-cell-line priors and clone-disjoint TRBC reliability?

## 3. Data, units, and reliability definition

- **Primary held-out screen**: Zhu et al. 2026, resting primary human CD4+ T cells, Donor 1 (`data/zhu2026/extract/D1_Rest_agg.npz`; 3,074,496 cells, 4,000-gene readout panel, 951 non-targeting guides).
- **Cross-donor ceiling validation screen**: Donor 2 (`data/zhu2026/extract/D2_Rest_agg.npz`; 4,000-gene panel; 3,789 readout genes shared with Donor 1).
- **Units**: Targeting genes present in the 4,000-gene readout panel with at least 5 cells in TRBC class 0 (TRBC2-only) and at least 5 cells in TRBC class 1 (TRBC1-dominant) (`n = 2,592` targets in Donor 1; `n = 1,578` shared usable targets across Donors 1 and 2). The target gene itself is excluded from every correlation.
- **Clone-disjoint reliability** (`rho_trbc`): For each target, class-0 response is the mean log1p(CP10K) of class-0 cells minus the class-0 non-targeting control mean; class-1 response is defined identically using class-1 non-targeting cells. `rho_trbc = 2r / (1 + r)` where `r` is the Pearson correlation between the two class responses (target gene excluded). For comparison only in the cross-donor ceiling check, random-half reliability (`rho_rand`) splits classified cells by random half bit.
- **Full observed response** (`D`): Equal-weight mean of the class-0 and class-1 responses (class-balanced to remove TRBC class-composition bias).
- **Cross-line priors (zero T-cell priors)**: Per-gene reliability, log effect size, log cell count, and linear-model error (`1 - r`) from all six cancer CRISPRi screens (`k562`, `rpe1`, `hepg2`, `jurkat`, `hct116_gw`, `hek293t_gw`). No T-cell statistic from either donor enters any prior.
- **Prior-availability stratum**: `complete = True` if the gene was measured in all six cancer-cell-line prior sources (`n = 224` of 2,592 targets, 8.6%); `complete = False` otherwise (`n = 2,368`).
- **Response model**: Linear model of Ahlmann-Eltze et al. (K = 10, kappa = 0.1), trained strictly on the training pool `P`. Error `e = 1 - r` (Pearson correlation with target gene excluded).
- **Target screen cell count**: Excluded from prospective features (`nocell`).

## 4. Split, blinding, and leak test

- Single split, seed `20261223`: `P = 40%`, `B = 25%`, `T = 35%` of the 2,592 usable Donor 1 targets (`P = 1,037`, `B = 648`, `T = 907`).
- Immediately after loading, all measurements of `T` (`D`, `H0`, `H1`, `rho_trbc`, `delta_norm`, `log_eff`) are set to `NaN` (`prospective_tcell.blind`).
- All outputs (predictions, predicted reliability, `SCP`, `NCP-nocell`, `Mond-prior`, `Rob2-prior`, `Mond-scale-prior`, pooled selection, and `Mond-select`) are computed and frozen to `results/prospective_tcell/frozen_tcell_d1.npz` with SHA-256 recorded in `prereg/FROZEN_v2_tcell.sha256`.
- A `leaktest` verifies that all frozen outputs are bit-identical with and without masking `T`.
- `unblind` verifies the SHA-256 hash and evaluates endpoints once.

## 5. Primary methods and pre-specified endpoints

Alpha = 0.10 for upper error bounds (target coverage 0.90); informative bound threshold `u < 0.8` (`r > 0.2`); triage threshold `rho_tilde > 0.1`; selection target `r > median(r[P])` at target FDR `q = 0.20`; `MIN_STRATUM = 20` fallback. All 95% confidence intervals use 2,000 bootstrap resamples of test perturbations.

| ID | Endpoint | Success criterion |
|---|---|---|
| E1 | Cancer-to-primary-T-cell reliability transfer | Spearman(`rho_tilde`, `rho_trbc`) on `T` >= 0.35 |
| E2 | Stratified coverage validity (`Mond-prior`, all `T`) | Marginal >= 0.87 AND both prior strata (`complete` and `incomplete`) >= 0.85 |
| E3 | Triaged low-reliability-third coverage (`Mond-prior`, `rho_tilde > 0.1`) | >= 0.85 and >= `SCP` + 0.03 |
| E4 | Stratified selection (`Mond-select`, all `T`) | FDP <= 0.25 in overall AND both prior strata (when >= 10 selected), and overall power >= 2 x model-only selection |
| E5 | Cross-donor ceiling validation (D1_Rest vs D2_Rest, 1,578 shared targets) | OLS slope of `r_cross` on `sqrt(max(rho_trbc_D1, 0) * max(rho_trbc_D2, 0))` in [0.75, 1.15] (compared descriptively against random-half reliability) |

## 6. Secondary and exploratory analyses (labelled as such)

- Pooled `NCP-nocell` and `SCP` comparisons within each prior stratum.
- 30 random re-splits of `D1_Rest` to measure Monte Carlo spread of `Mond-prior` and `Mond-select`.
- Random-half vs clone-disjoint TRBC reliability ceiling comparison on D1 x D2.
- `Mond-scale-prior` conditional coverage on informative bounds (`u < 0.8`).

## 7. Reporting

All five endpoints E1–E5 will be reported whether met or not, together with SHA-256 hashes of the manifest and frozen outputs. Any deviation required by a processing failure will be documented explicitly with reason and regenerated hashes.
