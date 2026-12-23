# Supplementary Note 1 | Protocol of the locked test (fixed before the K562 genome-wide screen was downloaded)

Protocol version 1.0 (6 December 2026), reproduced verbatim. SHA-256 of this protocol and of the 22 code and prior-data files it depends on: prereg/MANIFEST.sha256; frozen-output hash: prereg/FROZEN.sha256.

Deviations: the protocol and hashes were not published before unblinding; calibration stratified by prior availability was chosen after unblinding (Methods).


Version 1.0, 6 December 2026. Author: Kai Guo (GitHub: guokai8).

## 1. Status of data access at registration

This protocol, the analysis code and its SHA-256 hashes (MANIFEST.sha256) were fixed before the analyst downloaded or opened
any file of the target screen (figshare article 20029387: neither the single-cell nor the bulk files of the K562
genome-wide screen). General facts reported in the original publication (Replogle et al., Cell 2022) are known to the
analyst. All methods, thresholds and prior sources were developed on other screens (K562 essential, RPE1, HepG2, Jurkat,
X-Atlas HCT116 and HEK293T, including X-Atlas genome-wide target sets).

## 2. Question

A laboratory measures a pilot set of perturbations, trains a response model on it and must decide which predictions for
the remaining, unmeasured perturbations to trust. Do reliability-aware conformal error bounds and conformal selection,
with all analysis choices fixed in advance, deliver their stated guarantees and gains on a screen that was not used to
develop them?

## 3. Data and processing

- Target screen: Replogle et al. 2022, K562 genome-wide CRISPRi Perturb-seq, file `K562_gwps_raw_singlecell_01.h5ad`
  (figshare file 35775507, MD5 887e3e6a8c8df6eadf7a3030a53c9546).
- Aggregation: `code/data/extract_k562_replogle.py --prefix k562gwps --blind` (per-guide sums of log1p CP10K expression in
  two random halves of cells, half assignment seed 20261123). The `--blind` option computes no reliability or effect for
  any targeting guide.
- Units: target genes that are readout genes and have at least one cell in each half, as in all other screens
  (`c3_data.load`). The target gene itself is excluded from every correlation.
- Response model: linear model of Ahlmann-Eltze et al. (K = 10, lambda = 0.1), trained on the training pool only.
- Error: e = 1 - Pearson r between predicted and observed response.
- Features known before measurement: design (basal expression of the target, GO annotation count), neighbour priors from
  the training pool (GO and embedding neighbours), model-side signals (nearest-neighbour distance, prediction norm,
  embedding novelty) and cross-screen priors (reliability, effect, cell number and model error of the same gene) from
  K562 essential, RPE1, HepG2, Jurkat, X-Atlas HCT116 genome-wide and X-Atlas HEK293T genome-wide. Cell numbers of the
  target screen are not used as features ("nocell").

## 4. Split and blinding

- One split, seed 20261206: training pool P = 40%, calibration set B = 25%, test set T = 35% of units (`prospective.split`).
- Immediately after loading, all measurements of T (responses, both halves, measured reliability, effect size) are set
  to missing (`prospective.blind`). Error bounds, predicted reliability, selections and the predicted responses for T
  are then computed and saved (`prospective.freeze`). The SHA-256 of the frozen file is made public before unblinding.
- Leak test (`prospective.leaktest`, run on K562 essential before registration): all 28 frozen outputs were
  bit-identical with and without masking T, so frozen outputs cannot depend on test measurements.
- Unblinding (`prospective.unblind`) verifies the hash and evaluates the frozen predictions against T.

## 5. Methods compared

Standard split conformal (SCP); normalized conformal with model-side scale (NCP-model); reliability-aware normalized
conformal with nocell priors (NCP-nocell, primary method); its Gamma-robust versions (Gamma = 2, 3); conformalized
quantile regression, Mondrian (tertiles of predicted reliability) and weighted conformal with the same features. Miscoverage
alpha = 0.1. A bound is informative when it is below 0.8 (guaranteeing r > 0.2).

Triage: perturbations with predicted reliability rho_tilde > 0.1 (fitted on P from nocell priors) form the triaged subset;
B and T are both restricted by the same rule and bounds are recomputed. The threshold 0.1 was fixed from the X-Atlas
genome-wide analysis.

Selection: a prediction is good when r exceeds the median r in P. Conformal p-values with Benjamini-Hochberg at FDR 0.2;
predicted accuracy fitted on P with model-side features only ("model") or with model-side plus nocell priors ("nocell").

## 6. Primary endpoints and success criteria

Evaluated on T with the frozen predictions; 95% intervals by bootstrap over test perturbations (2,000 resamples).

| ID | Endpoint | Criterion |
|---|---|---|
| P1 | Selection, all targets | realized FDP of nocell selection <= 0.25 and power >= 2 x power of model-only selection |
| P2a | Triaged subset, coverage of the lowest tertile of measured reliability (tertiles within the triaged test set) | NCP-nocell >= 0.85 and >= SCP + 0.03 |
| P2b | Triaged subset, informative bounds | NCP-nocell fraction >= 0.10 |
| P3 | Validity | NCP-nocell marginal coverage >= 0.87 on all targets and on the triaged subset |
| P4 | Reliability is predictable before measurement | Spearman(rho_tilde, measured rho) on T >= 0.5 |

Expected results: P1 to P4 met. On all targets we expect no gain in low-tertile coverage, because standard conformal
already covered the low tertile in the X-Atlas genome-wide sets; this expectation is descriptive and not an endpoint.

## 7. Secondary and exploratory analyses (labelled as such in any report)

- Stratification of T by availability of a K562 essential prior.
- 30 random re-splits with the same code (`c3_bounds.py`, `c3_select.py`, `c3_gw_subset.py`).
- Retrospective references that use measured reliability of test perturbations (oracle Mondrian and CQR).
- Per-target accuracy across the full screen (`k562_phase3_minimal.py`) and use of the screen as a prior source.

## 8. Reporting

All primary endpoints will be reported whether met or not, together with the frozen-file hash. Any deviation from this
protocol (for example a processing failure that requires a code change) will be reported with its reason; if a code
change is needed before unblinding, the frozen outputs will be regenerated and the new hashes published before unblinding.
