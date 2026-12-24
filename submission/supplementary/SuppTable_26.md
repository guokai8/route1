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
