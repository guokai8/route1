# Supplementary Note 3 | Pre-registered validation v2 on primary human CD4+ T cells (Zhu et al. 2026)

Protocol version 1.0 (23 December 2026), reproduced verbatim from `prereg/PROTOCOL_v2_tcell.md`.

**Public pre-unblinding GitHub timestamp:**
- Repository: https://github.com/guokai8/route1
- Commit SHA (pushed publicly **before** `prospective_tcell.py unblind` was executed): `50ca2f6552d1f202fa0bdeaf8ab556acc006858e`
- Commit timestamp: `2026-12-23T22:10:49+08:00` (`2026-12-23T14:10:49Z`)
- Manifest SHA-256 (`prereg/MANIFEST_v2_tcell.sha256`, 12 entries covering protocol, code, and all 6 cancer-atlas prior tables)
- Frozen blinded predictions SHA-256 (`prereg/FROZEN_v2_tcell.sha256`): `ff0ee29ee7007ed4dcdbd6cb24360e8e66d64ac61ce815cf860b8443eed9c389`
- Leak test (`prospective_tcell.py leaktest` on K562 essential): 28/28 frozen outputs bit-identical with and without masking test targets (`mismatch=NONE`).

**Deviations:** None. All five pre-specified endpoints E1–E5 are reported exactly as evaluated at unblinding (1 passed, 4 failed), followed by a clearly labelled post-unblinding exploratory diagnostic explaining the quiescent-signal boundary condition.

---

## Protocol (verbatim)

Version 1.0, 23 December 2026. Author: Kai Guo (GitHub: guokai8).

### 1. Status of data access at registration

At registration, the analyst has inspected only the file schema of `data/zhu2026/extract/D1_Rest_agg.npz` and `D2_Rest_agg.npz` (array shapes, gene-panel size, guide-type counts, TRBC cell counts, and gene-symbol overlap with the cancer-cell-line prior tables). No perturbation response vector, clone-disjoint target reliability, prediction-model accuracy, error bound, or selection metric has been computed on either donor before freezing this protocol and its SHA-256 manifest (`prereg/MANIFEST_v2_tcell.sha256`).

The two methods tested prospectively here—calibration stratified by prior availability (`Mond-prior`) and conformal selection stratified by prior availability (`Mond-select`)—were developed after unblinding the K562 genome-wide screen and have never been tested on primary human T cells.

### 2. Scientific question

Do reliability-aware conformal error bounds (`Mond-prior`) and conformal selection (`Mond-select`), both stratified by pre-measurement cross-atlas prior availability, deliver valid stratum-level coverage and FDR control on an untouched non-cancer biological system—primary human CD4+ T cells—using only cancer-cell-line priors and clone-disjoint TRBC reliability?

### 3. Data, units, and reliability definition

- **Primary held-out screen**: Zhu et al. 2026, resting primary human CD4+ T cells, Donor 1 (`data/zhu2026/extract/D1_Rest_agg.npz`; 3,074,496 cells, 4,000-gene readout panel, 951 non-targeting guides).
- **Cross-donor ceiling validation screen**: Donor 2 (`data/zhu2026/extract/D2_Rest_agg.npz`; 4,000-gene panel; 3,789 readout genes shared with Donor 1).
- **Units**: Targeting genes present in the 4,000-gene readout panel with at least 5 cells in TRBC class 0 (TRBC2-only) and at least 5 cells in TRBC class 1 (TRBC1-dominant) (`n = 2,592` targets in Donor 1; `n = 1,578` shared usable targets across Donors 1 and 2). The target gene itself is excluded from every correlation.
- **Clone-disjoint reliability** (`rho_trbc`): For each target, class-0 response is the mean log1p(CP10K) of class-0 cells minus the class-0 non-targeting control mean; class-1 response is defined identically using class-1 non-targeting cells. `rho_trbc = 2r / (1 + r)` where `r` is the Pearson correlation between the two class responses (target gene excluded). For comparison only in the cross-donor ceiling check, random-half reliability (`rho_rand`) splits classified cells by random half bit.
- **Full observed response** (`D`): Equal-weight mean of the class-0 and class-1 responses (class-balanced to remove TRBC class-composition bias).
- **Cross-line priors (zero T-cell priors)**: Per-gene reliability, log effect size, log cell count, and linear-model error (`1 - r`) from all six cancer CRISPRi screens (`k562`, `rpe1`, `hepg2`, `jurkat`, `hct116_gw`, `hek293t_gw`). No T-cell statistic from either donor enters any prior.
- **Prior-availability stratum**: `complete = True` if the gene was measured in all six cancer-cell-line prior sources (`n = 224` of 2,592 targets, 8.6%); `complete = False` otherwise (`n = 2,368`).
- **Response model**: Linear model of Ahlmann-Eltze et al. (K = 10, kappa = 0.1), trained strictly on the training pool `P`. Error `e = 1 - r` (Pearson correlation with target gene excluded).
- **Target screen cell count**: Excluded from prospective features (`nocell`).

### 4. Split, blinding, and leak test

- Single split, seed `20261223`: `P = 40%`, `B = 25%`, `T = 35%` of the 2,592 usable Donor 1 targets (`P = 1,037`, `B = 648`, `T = 907`).
- Immediately after loading, all measurements of `T` (`D`, `H0`, `H1`, `rho_trbc`, `delta_norm`, `log_eff`) are set to `NaN` (`prospective_tcell.blind`).
- All outputs (predictions, predicted reliability, `SCP`, `NCP-nocell`, `Mond-prior`, `Rob2-prior`, `Mond-scale-prior`, pooled selection, and `Mond-select`) are computed and frozen to `results/prospective_tcell/frozen_tcell_d1.npz` with SHA-256 recorded in `prereg/FROZEN_v2_tcell.sha256`.
- A `leaktest` verifies that all frozen outputs are bit-identical with and without masking `T`.
- `unblind` verifies the SHA-256 hash and evaluates endpoints once.

### 5. Pre-specified endpoints and unblinded outcomes

| ID | Endpoint | Criterion | Outcome | Result |
|---|---|---|---|---|
| E1 | Cancer-to-primary-T-cell reliability transfer | Spearman(ρ̃, ρ̂_TRBC) on T ≥ 0.35 | Not met | 0.117 (median ρ̂_TRBC = 0.047; 1.8% ≥ 0.5) |
| E2 | Stratified coverage validity (`Mond-prior`, all T) | Marginal ≥ 0.87 and both strata ≥ 0.85 | **Met** | Marginal 0.871; complete 0.905; incomplete 0.868 |
| E3 | Triaged low-reliability-third coverage (`Mond-prior`, ρ̃ > 0.1) | ≥ 0.85 and ≥ SCP + 0.03 | Not met | 0.930 vs SCP 0.953 (n = 130; median r = 0.096) |
| E4 | Stratified selection (`Mond-select`, all T) | FDP ≤ 0.25 (all & strata) and power ≥ 2 × model-only | Not met | FDP 0.000 (0 selected — conservative abstention); power 0.000 vs 0.024 |
| E5 | Cross-donor ceiling validation (D1_Rest vs D2_Rest, n = 1,578) | OLS slope in [0.75, 1.15] | Not met | Slope 0.496, r = 0.481 (vs random-half slope 0.143, r = 0.217) |

### 6. Exploratory post-unblinding diagnostics

These analyses were performed after unblinding and are strictly descriptive:
- **Why E1 was low**: Resting primary CD4+ T cells exhibit minimal transcriptional response for most targets (median ρ̂_TRBC = 0.047; only 1.8% ≥ 0.5), whereas random-half reliability is heavily inflated by clonal sharing (median 0.280). Restricting to targets with complete cancer-atlas priors (n = 84) raised Spearman(ρ̃, ρ̂_TRBC) to 0.340 (vs 0.118 for random-half); restricting to well-sampled targets with ≥ 50 cells per TRBC class (n = 122) raised it to 0.282; restricting to the triaged subset (n = 130) raised it to 0.291.
- **Why E5 slope was 0.496 vs random-half 0.143**: In bins of expected cross-donor correlation, random-half reliability dramatically over-predicted observed agreement (e.g., for expected (0.6, 0.8], n = 95, mean expected 0.671 vs observed 0.104; for (0.8, 1.0], n = 12, expected 0.849 vs observed 0.291; 74.9% of all targets fell more than 0.15 below expectation). Clone-disjoint TRBC sharply reduced this collapse (11.2% below expectation by > 0.15; for (0.4, 0.6], expected 0.484 vs observed 0.350; for (0.6, 0.8], expected 0.640 vs observed 0.552).

---

### 7. Post-hoc companion analysis: 4-donor donor-disjoint primary CD4+ T cells (`Rest`, `Stim8hr`, `Stim48hr`)

This section is strictly a **post-hoc companion analysis** and does **not** modify any pre-registered endpoint E1–E5 above (GitHub commit `50ca2f6`). To separate single-donor TRBC cell-dropout from genuine biological signal and cross-lineage transfer limits, we aggregated Zhu et al.'s `GWCD4i.pseudobulk_merged.h5ad` across all four donors using a `10xrun_id`-balanced 2-vs-2 donor-disjoint split (`half0`: `CE0008162`, `CE0006864`; `half1`: `CE0010866`, `CE0008678`), which is strictly clone- and donor-disjoint while retaining 100% of cells (4,000-gene readout panel excluding TCR constant and mitochondrial genes; `≥ 20` cells per half; zero T-cell priors, six cancer-atlas priors only; `code/analysis/tcell_stim_aggregate.py` and `tcell_stim_eval.py`).

- **Null check and recovered signal:** Non-targeting guide reliability stayed near zero in all three conditions (`Rest` median `0.055`, `3.8% ≥ 0.5`; `Stim8hr` `0.036`, `1.6%`; `Stim48hr` `0.039`, `0.8%`), while target reliability rose substantially over single-donor resting TRBC (`0.047`, `1.8% ≥ 0.5`) to `0.168` (`13.1% ≥ 0.5`, `n = 3,241`), `0.154` (`11.7%`, `n = 3,210`) and `0.145` (`10.4%`, `n = 3,193`).
- **Cross-lineage transfer and calibration:** Linear-model accuracy tracked reliability modestly (`ρs(r, ρ̂) = 0.229–0.297`, comparable to X-Atlas genome-wide `0.29–0.30`), whereas cancer-to-T-cell reliability prediction remained weak (`ρs(ρ̃, ρ̂) = 0.131` `Rest`, `0.182` `Stim8hr`, `0.143` `Stim48hr`), isolating missing same-lineage atlas priors as the primary bottleneck. Nevertheless, `Mond-prior` corrected the modest complete-prior under-coverage of pooled `NCP-nocell` (`Stim48hr`, 30 splits: `0.868 → 0.910`, marginal `0.899`, lowest third `0.908`, incomplete `0.898`; `Rest`, 10 splits: `0.884 → 0.904`). Selection at the training-pool median (`q = 0.20`) maintained FDR control across strata (`Stim48hr` `Mond-select`: `5.4` targets, `FDP = 0.099`, `comp = 0.024`, `incomp = 0.087`; `Rest` `Mond-select`: `19.5` targets, `FDP = 0.205`, power `0.021` vs `0.003` model-only). Full tables: Supplementary Table 23 (Part E).
