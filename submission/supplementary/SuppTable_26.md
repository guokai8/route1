**Supplementary Table 26 | Deep and nonlinear perturbation-response models: 5-fold reliability diagnostics, conformal bounds, and selection.**

All panels report exact 5-fold cross-fitting metrics. For GEARS (K562, RPE1) and scGPT (K562), conformal bounds and selection use exchangeable within-fold B/T splits (20 repetitions × 5 folds = 100 splits, threshold `r > 0.3`, FDR `q = 0.20`). For scGPT-embedding Residual MLP on full K562 genome-wide (7,684 targets; 7,592/7,684 = 98.8% mapped to pretrained whole-human gene tokens), evaluation uses both 5-fold CV and the exact K562 GW locked split (`P = 3,074`, `B = 1,921`, `T = 2,689`).


### Part A | 5-fold reliability and confidence diagnostics (GEARS & scGPT)

| model | screen | n | n_lin_overlap | rho_med | r_med | r_med_lin_overlap | spearman_r_rho | spearman_r_rho_lin_overlap | spearman_unc_r | spearman_nn_r | augrc_unc | augrc_rho | augrc_rand |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| GEARS (K562) | k562 | 1087 | 412 | 0.678 | 0.340 | 0.361 | 0.606 | 0.622 | -0.436 | 0.703 | 0.342 | 0.276 | 0.314 |
| scGPT (K562) | k562 | 1092 | 412 | 0.681 | 0.292 | 0.333 | 0.551 | 0.578 | -0.164 | 0.387 | 0.356 | 0.314 | 0.345 |
| GEARS (RPE1) | rpe1 | 1534 | 650 | 0.819 | 0.660 | 0.670 | 0.639 | 0.624 | -0.043 | 0.462 | 0.212 | 0.162 | 0.206 |

### Part B | Exchangeable within-fold conformal bounds (target coverage 0.90)

| model | method | marg | low | med_u | info | augrc |
| --- | --- | --- | --- | --- | --- | --- |
| GEARS (K562) | SCP | 0.895 | 0.804 | 0.898 | 0.000 | 0.317 |
| GEARS (K562) | NCP-model | 0.901 | 0.832 | 0.915 | 0.395 | 0.273 |
| GEARS (K562) | NCP-xline | 0.903 | 0.863 | 0.846 | 0.447 | 0.265 |
| GEARS (K562) | Mond-prior | 0.907 | 0.870 | 0.850 | 0.442 | 0.265 |
| GEARS (K562) | Rob2-xline | 0.953 | 0.931 | 0.927 | 0.367 | 0.265 |
| GEARS (K562) | Oracle-Mond | 0.909 | 0.907 | 0.886 | 0.401 | 0.270 |
| scGPT (K562) | SCP | 0.904 | 0.860 | 0.933 | 0.000 | 0.347 |
| scGPT (K562) | NCP-model | 0.903 | 0.876 | 0.998 | 0.125 | 0.326 |
| scGPT (K562) | NCP-xline | 0.902 | 0.899 | 0.904 | 0.301 | 0.308 |
| scGPT (K562) | Mond-prior | 0.904 | 0.902 | 0.906 | 0.299 | 0.308 |
| scGPT (K562) | Rob2-xline | 0.954 | 0.958 | 0.986 | 0.220 | 0.308 |
| scGPT (K562) | Oracle-Mond | 0.913 | 0.911 | 1.016 | 0.177 | 0.319 |
| GEARS (RPE1) | SCP | 0.903 | 0.792 | 0.832 | 0.440 | 0.206 |
| GEARS (RPE1) | NCP-model | 0.903 | 0.801 | 0.804 | 0.540 | 0.171 |
| GEARS (RPE1) | NCP-xline | 0.902 | 0.814 | 0.544 | 0.768 | 0.149 |
| GEARS (RPE1) | Mond-prior | 0.903 | 0.820 | 0.547 | 0.755 | 0.149 |
| GEARS (RPE1) | Rob2-xline | 0.950 | 0.904 | 0.627 | 0.668 | 0.149 |
| GEARS (RPE1) | Oracle-Mond | 0.909 | 0.903 | 0.716 | 0.610 | 0.160 |

### Part C | Exchangeable within-fold conformal selection (`r > 0.3`, FDR `q = 0.20`)

| model | method | fdp | power | n_sel |
| --- | --- | --- | --- | --- |
| GEARS (K562) | model-pool | 0.213 | 0.746 | 59.340 |
| GEARS (K562) | xline-pool | 0.201 | 0.871 | 67.820 |
| GEARS (K562) | xline-mond | 0.203 | 0.873 | 68.140 |
| scGPT (K562) | model-pool | 0.145 | 0.155 | 10.910 |
| scGPT (K562) | xline-pool | 0.196 | 0.627 | 42.760 |
| scGPT (K562) | xline-mond | 0.203 | 0.642 | 44.100 |
| GEARS (RPE1) | model-pool | 0.140 | 1.000 | 153.800 |
| GEARS (RPE1) | xline-pool | 0.140 | 1.000 | 153.770 |
| GEARS (RPE1) | xline-mond | 0.119 | 0.979 | 147.020 |

### Part D | Full K562 genome-wide scGPT-embedding Residual MLP & Ridge (7,684 targets, exact locked split)

```text
scGPT-embedding Residual MLP on FULL K562 GW (n=7684, mapped=7592/7684=0.988, time=1.3 min)

### 5-fold CV (all 7,684 targets)
  MLP   median r=0.041, r>0.5=0.024, r>ceil+0.05=0.020, Spearman(r,rho)=0.581, Spearman(MC_conf,r)=0.055, Spearman(NN,r)=0.242
  Ridge median r=0.027, r>0.5=0.030, r>ceil+0.05=0.014, Spearman(r,rho)=0.497

### Locked split (P=3074, B=1921, T=2689, comp=624, triaged=1402)
  Spearman(rho_tilde, rho)=0.699
  ALL TARGETS:
    SCP          marg=0.889 low1/3=0.866 comp=0.954 incomp=0.869 info<0.8=0.000 AUGRC=0.472
    NCP-model    marg=0.894 low1/3=0.857 comp=0.954 incomp=0.876 info<0.8=0.000 AUGRC=0.461
    NCP-nocell   marg=0.894 low1/3=0.933 comp=0.798 incomp=0.923 info<0.8=0.046 AUGRC=0.452
    Mond-prior   marg=0.891 low1/3=0.906 comp=0.905 incomp=0.886 info<0.8=0.026 AUGRC=0.453
    Rob2-prior   marg=0.939 low1/3=0.954 comp=0.944 incomp=0.938 info<0.8=0.017 AUGRC=0.453
  TRIAGED (rho_tilde>0.1, n=1402):
    SCP          marg=0.894 low1/3=0.797 comp=0.952 incomp=0.852 info<0.8=0.000
    NCP-nocell   marg=0.902 low1/3=0.910 comp=0.859 incomp=0.934 info<0.8=0.066
    Mond-prior   marg=0.890 low1/3=0.869 comp=0.905 incomp=0.879 info<0.8=0.050
  SELECTION (r > 0.024, q=0.20):
    model_pool   FDP=0.138 pow=0.018 n=29 | comp_FDP=0.045 incomp_FDP=0.429
    nocell_pool  FDP=0.188 pow=0.572 n=994 | comp_FDP=0.101 incomp_FDP=0.306
    nocell_mond  FDP=0.164 pow=0.528 n=890 | comp_FDP=0.146 incomp_FDP=0.207
```

### Part E | Arc Institute STATE (`ST-SE-Replogle`, Cell 2026): pseudobulk and single-cell distributional metrics (Energy, RBF-MMD², 1-Wasserstein)

```text
=== Arc Institute STATE (ST-SE-Replogle, Cell 2026) — 4 Weissman cell lines (30 exchangeable splits) ===

--- Diagnostics ---
screen  n_state  n_matched  rho_med  r_state_med  r_lin_med  overlap_med  frac_gt_ceil_005  sp_r_rho  sp_ov_rho  sp_lfc_rho  sp_disc_rho  n_complete
  K562      968        968    0.429        0.257      0.255        0.056             0.006     0.822      0.809       0.670        0.757         967
  RPE1     1061       1060    0.723        0.519      0.557        0.143             0.009     0.778      0.765       0.725        0.664         908
 HepG2      945        945    0.465        0.316      0.366        0.050             0.014     0.828      0.875       0.776        0.714         820
Jurkat     1084       1083    0.472        0.215      0.322        0.030             0.005     0.787      0.783       0.556        0.696         926

--- Conformal Bounds (target coverage 0.90) ---
screen          metric      method  marg   low  info  augrc
  K562 1-pearson_delta         SCP 0.894 0.741 0.000  0.347
  K562 1-pearson_delta  NCP-design 0.901 0.805 0.079  0.331
  K562 1-pearson_delta   NCP-prior 0.902 0.851 0.179  0.312
  K562 1-pearson_delta   NCP-xline 0.900 0.951 0.324  0.272
  K562 1-pearson_delta  Mond-prior 0.900 0.951 0.324  0.272
  K562 1-pearson_delta  Rob2-prior 0.953 0.976 0.260  0.272
  K562 1-pearson_delta Oracle-Mond 0.902 0.912 0.229  0.292
  K562  1-overlap_at_N         SCP 1.000 1.000 0.000  0.432
  K562  1-overlap_at_N  NCP-design 0.903 0.842 0.029  0.420
  K562  1-overlap_at_N   NCP-prior 0.902 0.886 0.073  0.409
  K562  1-overlap_at_N   NCP-xline 0.901 0.973 0.175  0.388
  K562  1-overlap_at_N  Mond-prior 0.901 0.973 0.175  0.388
  K562  1-overlap_at_N  Rob2-prior 0.949 0.989 0.135  0.388
  K562  1-overlap_at_N Oracle-Mond 0.905 0.914 0.041  0.403
  RPE1 1-pearson_delta         SCP 0.911 0.794 0.000  0.271
  RPE1 1-pearson_delta  NCP-design 0.908 0.803 0.132  0.257
  RPE1 1-pearson_delta   NCP-prior 0.899 0.807 0.217  0.242
  RPE1 1-pearson_delta   NCP-xline 0.901 0.888 0.492  0.186
  RPE1 1-pearson_delta  Mond-prior 0.902 0.889 0.488  0.187
  RPE1 1-pearson_delta  Rob2-prior 0.952 0.950 0.417  0.187
  RPE1 1-pearson_delta Oracle-Mond 0.906 0.911 0.399  0.207
  RPE1  1-overlap_at_N         SCP 1.000 1.000 0.000  0.377
  RPE1  1-overlap_at_N  NCP-design 0.908 0.833 0.059  0.365
  RPE1  1-overlap_at_N   NCP-prior 0.903 0.854 0.104  0.355
  RPE1  1-overlap_at_N   NCP-xline 0.904 0.936 0.327  0.316
  RPE1  1-overlap_at_N  Mond-prior 0.902 0.931 0.326  0.317
  RPE1  1-overlap_at_N  Rob2-prior 0.948 0.967 0.280  0.317
  RPE1  1-overlap_at_N Oracle-Mond 0.907 0.899 0.110  0.338
 HepG2 1-pearson_delta         SCP 0.896 0.778 0.000  0.318
 HepG2 1-pearson_delta  NCP-design 0.901 0.817 0.110  0.297
 HepG2 1-pearson_delta   NCP-prior 0.911 0.855 0.196  0.277
 HepG2 1-pearson_delta   NCP-xline 0.903 0.939 0.378  0.232
 HepG2 1-pearson_delta  Mond-prior 0.903 0.936 0.373  0.233
 HepG2 1-pearson_delta  Rob2-prior 0.955 0.977 0.309  0.233
 HepG2 1-pearson_delta Oracle-Mond 0.906 0.899 0.322  0.251
 HepG2  1-overlap_at_N         SCP 1.000 1.000 0.000  0.411
 HepG2  1-overlap_at_N  NCP-design 0.898 0.829 0.055  0.394
 HepG2  1-overlap_at_N   NCP-prior 0.909 0.872 0.139  0.377
 HepG2  1-overlap_at_N   NCP-xline 0.904 0.960 0.247  0.352
 HepG2  1-overlap_at_N  Mond-prior 0.902 0.955 0.243  0.353
 HepG2  1-overlap_at_N  Rob2-prior 0.953 0.985 0.195  0.353
 HepG2  1-overlap_at_N Oracle-Mond 0.905 0.900 0.127  0.363
Jurkat 1-pearson_delta         SCP 0.897 0.766 0.000  0.357
Jurkat 1-pearson_delta  NCP-design 0.895 0.795 0.063  0.345
Jurkat 1-pearson_delta   NCP-prior 0.893 0.836 0.168  0.326
Jurkat 1-pearson_delta   NCP-xline 0.891 0.949 0.322  0.288
Jurkat 1-pearson_delta  Mond-prior 0.894 0.953 0.318  0.288
Jurkat 1-pearson_delta  Rob2-prior 0.947 0.982 0.258  0.288
Jurkat 1-pearson_delta Oracle-Mond 0.903 0.901 0.204  0.305
Jurkat  1-overlap_at_N         SCP 1.000 1.000 0.000  0.444
Jurkat  1-overlap_at_N  NCP-design 0.894 0.827 0.012  0.436
Jurkat  1-overlap_at_N   NCP-prior 0.892 0.874 0.061  0.425
Jurkat  1-overlap_at_N   NCP-xline 0.899 0.967 0.162  0.408
Jurkat  1-overlap_at_N  Mond-prior 0.903 0.970 0.158  0.408
Jurkat  1-overlap_at_N  Rob2-prior 0.951 0.988 0.122  0.408
Jurkat  1-overlap_at_N Oracle-Mond 0.895 0.892 0.023  0.420

--- Conformal Selection on pearson_delta (q = 0.20) ---
screen      thr      method   fdp  power   n_sel
  K562 r_gt_0.3 design-pool 0.100  0.022   5.633
  K562 r_gt_0.3  xline-pool 0.207  0.867 171.267
  K562 r_gt_0.3 Mond-select 0.207  0.866 171.167
  K562    med_P design-pool 0.105  0.024   6.533
  K562    med_P  xline-pool 0.201  0.888 187.033
  K562    med_P Mond-select 0.201  0.887 186.867
  RPE1 r_gt_0.3 design-pool 0.096  0.032  11.333
  RPE1 r_gt_0.3  xline-pool 0.197  0.912 275.600
  RPE1 r_gt_0.3 Mond-select 0.202  0.877 266.067
  RPE1    med_P design-pool 0.056  0.012   3.500
  RPE1    med_P  xline-pool 0.198  0.872 204.900
  RPE1    med_P Mond-select 0.205  0.853 202.067
 HepG2 r_gt_0.3 design-pool 0.162  0.050  12.767
 HepG2 r_gt_0.3  xline-pool 0.184  0.846 180.433
 HepG2 r_gt_0.3 Mond-select 0.189  0.838 179.767
 HepG2    med_P design-pool 0.179  0.051  13.133
 HepG2    med_P  xline-pool 0.187  0.856 175.767
 HepG2    med_P Mond-select 0.196  0.849 176.233
Jurkat r_gt_0.3 design-pool 0.082  0.010   3.000
Jurkat r_gt_0.3  xline-pool 0.215  0.838 167.933
Jurkat r_gt_0.3 Mond-select 0.213  0.806 161.167
Jurkat    med_P design-pool 0.077  0.024   7.667
Jurkat    med_P  xline-pool 0.212  0.848 205.333
Jurkat    med_P Mond-select 0.220  0.820 200.600
```
