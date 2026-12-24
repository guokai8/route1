**Supplementary Table 24 | Summary of cross-experiment ceiling validation, sparse-response power, and paired NTC-regression four-class atlas.**

Gene-level tables are provided as **Supplementary Data 1** (`SuppData_01_crossexp_ceiling.tsv.gz`; 1,845 shared K562 targets, raw and centred) and **Supplementary Data 2** (`SuppData_02_gw_ceiling_atlas.tsv.gz`; 29,331 target rows across K562, HCT116*, and HEK293T* genome-wide screens).

### Part A | Cross-experiment ceiling validation by expected correlation bin (K562 essential vs genome-wide, n = 1,845)

| bin | n | exp_mean | obs_mean | bias_mean | slope | intercept | pearson | frac_gt_exp_005 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| [0, 0.1] | 279 | 0.040 | 0.034 | -0.006 | 0.344 | 0.020 | 0.264 | 0.082 |
| (0.1, 0.2] | 214 | 0.149 | 0.113 | -0.036 | 0.833 | -0.011 | 0.439 | 0.023 |
| (0.2, 0.4] | 392 | 0.300 | 0.256 | -0.045 | 0.981 | -0.039 | 0.771 | 0.020 |
| (0.4, 0.6] | 422 | 0.503 | 0.446 | -0.057 | 0.944 | -0.029 | 0.781 | 0.007 |
| (0.6, 0.8] | 383 | 0.700 | 0.640 | -0.061 | 0.959 | -0.032 | 0.832 | 0.000 |
| (0.8, 1.0] | 155 | 0.863 | 0.806 | -0.056 | 1.002 | -0.058 | 0.844 | 0.000 |
| ALL | 1845 | 0.420 | 0.375 | -0.045 | 0.939 | -0.020 | 0.985 | 0.021 |

- Spearman(resid, n_cells_ess) = -0.1361 (p=4.41e-09, n=1845)
- Spearman(resid, n_cells_gw) = -0.0143 (p=5.38e-01, n=1845)
- Spearman(resid, knockdown) = -0.1678 (p=4.03e-13, n=1845)
- [expected<=0.2] Spearman(resid, n_cells_gw) = 0.0161 (n=493)
- [expected>0.5] Spearman(resid, n_cells_gw) = -0.1013 (n=761)
- Common strong-response genes (>=3/4 Weissman lines rho>0.25): n=1333
- HCT116 GW*: K562-ess det=0.358 (n=1790) | common-ess det=0.490 (n=1276) | other det=0.034 (n=9536)
- HEK293T GW*: K562-ess det=0.084 (n=1786) | common-ess det=0.122 (n=1274) | other det=0.016 (n=9561)


### Part B | Four-class ceiling atlas under sparse-sensitive tests and paired NTC regression (1% FPR)

| Screen | Mode | Statistic | n | Detectable | KD+resp | KD+noresp | Ess det. | Non-ess det. | Resp ceil>0.5 | Ceil≤0.5 | Med. ceil | Cells mult. |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| K562 GW | no_ntc_reg | L2 | 7684 | 0.342 | 0.332 | 0.616 | 0.763 | 0.209 | 0.852 | 0.707 | 0.318 | 1.243 |
| K562 GW | no_ntc_reg | top50 | 7684 | 0.311 | 0.302 | 0.646 | 0.690 | 0.191 | 0.886 | 0.707 | 0.318 | 1.283 |
| K562 GW | no_ntc_reg | top100 | 7684 | 0.333 | 0.323 | 0.625 | 0.725 | 0.208 | 0.862 | 0.707 | 0.318 | 1.259 |
| K562 GW | no_ntc_reg | ztop50 | 7684 | 0.340 | 0.331 | 0.618 | 0.734 | 0.216 | 0.826 | 0.707 | 0.318 | 1.405 |
| HCT116 GW* | no_ntc_reg | L2 | 10812 | 0.088 | 0.084 | 0.671 | 0.358 | 0.034 | 0.993 | 0.850 | 0.248 | 1.957 |
| HCT116 GW* | no_ntc_reg | top50 | 10812 | 0.103 | 0.097 | 0.658 | 0.366 | 0.051 | 0.901 | 0.850 | 0.248 | 1.354 |
| HCT116 GW* | no_ntc_reg | top100 | 10812 | 0.117 | 0.109 | 0.646 | 0.410 | 0.058 | 0.902 | 0.850 | 0.248 | 1.364 |
| HCT116 GW* | no_ntc_reg | ztop50 | 10812 | 0.134 | 0.124 | 0.631 | 0.435 | 0.075 | 0.802 | 0.850 | 0.248 | 1.536 |
| HCT116 GW* | with_ntc_reg | L2 | 10812 | 0.147 | 0.138 | 0.617 | 0.500 | 0.077 | 0.807 | 0.879 | 0.207 | 1.241 |
| HCT116 GW* | with_ntc_reg | top50 | 10812 | 0.097 | 0.091 | 0.664 | 0.345 | 0.048 | 0.897 | 0.879 | 0.207 | 1.282 |
| HCT116 GW* | with_ntc_reg | top100 | 10812 | 0.114 | 0.106 | 0.648 | 0.403 | 0.057 | 0.889 | 0.879 | 0.207 | 1.282 |
| HCT116 GW* | with_ntc_reg | ztop50 | 10812 | 0.151 | 0.138 | 0.617 | 0.461 | 0.090 | 0.723 | 0.879 | 0.207 | 1.574 |
| HEK293T GW* | no_ntc_reg | L2 | 10835 | 0.028 | 0.023 | 0.715 | 0.084 | 0.017 | 1.000 | 0.654 | 0.392 | — |
| HEK293T GW* | no_ntc_reg | top50 | 10835 | 0.058 | 0.051 | 0.688 | 0.186 | 0.032 | 0.984 | 0.654 | 0.392 | 1.655 |
| HEK293T GW* | no_ntc_reg | top100 | 10835 | 0.048 | 0.041 | 0.697 | 0.151 | 0.027 | 1.000 | 0.654 | 0.392 | — |
| HEK293T GW* | no_ntc_reg | ztop50 | 10835 | 0.115 | 0.101 | 0.638 | 0.373 | 0.064 | 0.844 | 0.654 | 0.392 | 1.559 |
| HEK293T GW* | with_ntc_reg | L2 | 10835 | 0.126 | 0.112 | 0.626 | 0.466 | 0.058 | 0.660 | 0.915 | 0.257 | 1.413 |
| HEK293T GW* | with_ntc_reg | top50 | 10835 | 0.120 | 0.109 | 0.630 | 0.408 | 0.063 | 0.673 | 0.915 | 0.257 | 1.539 |
| HEK293T GW* | with_ntc_reg | top100 | 10835 | 0.131 | 0.119 | 0.620 | 0.456 | 0.067 | 0.635 | 0.915 | 0.257 | 1.462 |
| HEK293T GW* | with_ntc_reg | ztop50 | 10835 | 0.141 | 0.125 | 0.614 | 0.453 | 0.079 | 0.580 | 0.915 | 0.257 | 1.677 |

Synthetic sparse detection power (1% FPR, 200 replicates per setting; full grid in `results/ceiling/a1_power_sparse_ntc.json`): for s = 10 genes at δ = 0.2 log1p-CP10K, `ztop50` achieved power 0.79 (K562 GW), 0.91–0.93 (HCT116 GW*) and 0.95–0.96 (HEK293T GW*), versus 0.01–0.09 for full-gene `L2`. Across all three screens under paired NTC regression, 61–62% of all targets were effective knockdowns (KD ≥ 0.3) without a detectable response even under `ztop50`.


### Part C | Genome-wide practical utility and targeted depth-allocation ROI

| screen | n_targets | frac_ceil_gt_05 | frac_ceil_gt_02 | n_detectable | frac_detectable | n_undersampled_resp | frac_undersampled_resp | med_cells_mult | total_cells_M | extra_targeted_cells_M | extra_uniform_medmult_M | extra_pct_of_screen | savings_vs_uniform_pct | savings_vs_2x_pct |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| K562 GW | 7684 | 0.293 | 0.735 | 2631 | 0.342 | 388 | 0.050 | 1.243 | 1.471 | 0.032 | 0.357 | 2.181 | 91.006 | 97.819 |
| HCT116 GW* | 10812 | 0.121 | 0.520 | 948 | 0.088 | 65 | 0.006 | 2.002 | 1.832 | 0.037 | 1.835 | 2.021 | 97.982 | 97.979 |
| HEK293T GW* | 10835 | 0.085 | 0.714 | 306 | 0.028 | 116 | 0.011 | 2.579 | 2.446 | 0.083 | 3.863 | 3.374 | 97.863 | 96.626 |

```text
K562 GW locked test triage ROI (T=2,689, triaged rho_tilde>0.1: 1,407 = 52.3%):
r_linear > 0.5  : total= 137 | in triaged (52.3%)= 137 (100.0% recall) | in sel_pool (36.0%)= 135 (98.5% recall)
r_linear > 0.3  : total= 424 | in triaged (52.3%)= 409 (96.5% recall) | in sel_pool (36.0%)= 392 (92.5% recall)
ceiling > 0.5   : total= 789 | in triaged (52.3%)= 730 (92.5% recall) | in sel_pool (36.0%)= 652 (82.6% recall)
detectable_resp : total= 923 | in triaged (52.3%)= 828 (89.7% recall) | in sel_pool (36.0%)= 717 (77.7% recall)
```

