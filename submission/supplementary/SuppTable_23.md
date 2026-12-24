**Supplementary Table 23 | Locked test on the held-out K562 genome-wide screen: pre-specified endpoints and calibration stratified by prior availability.**

| Endpoint                          | Criterion                                                                | Met   | Result                                                                            |
|:----------------------------------|:-------------------------------------------------------------------------|:------|:----------------------------------------------------------------------------------|
| P1                                | Selection, all targets: FDP ≤ 0.25 and power ≥ 2 × model-side            | yes   | FDP 0.202; power 0.585 vs 0.131                                                   |
| P2a                               | Triaged, lowest-reliability third: coverage ≥ 0.85 and ≥ standard + 0.03 | yes   | 0.904 vs SCP 0.838                                                                |
| P2b                               | Triaged, informative bounds ≥ 0.10                                       | yes   | 0.218 (SCP 0.000)                                                                 |
| P3                                | Marginal coverage ≥ 0.87 (all and triaged)                               | yes   | 0.902 / 0.880                                                                     |
| P4                                | Spearman(ρ̃, ρ̂) ≥ 0.5                                                   | yes   | 0.697                                                                             |
| stratification (after unblinding) | K562 GW (locked split), all, pooled                                      |       | marginal 0.902; complete priors 0.795; incomplete priors 0.935; informative 0.122 |
| stratification (after unblinding) | K562 GW (locked split), all, stratified                                  |       | marginal 0.898; complete priors 0.915; incomplete priors 0.893; informative 0.097 |
| stratification (after unblinding) | K562 GW (locked split), triaged, pooled                                  |       | marginal 0.880; complete priors 0.821; incomplete priors 0.923; informative 0.218 |
| stratification (after unblinding) | K562 GW (locked split), triaged, stratified                              |       | marginal 0.900; complete priors 0.911; incomplete priors 0.893; informative 0.179 |
| stratification (after unblinding) | HCT116 GW* (10 splits), all, pooled                                      |       | marginal 0.901; complete priors 0.738; incomplete priors 0.936; informative 0.050 |
| stratification (after unblinding) | HCT116 GW* (10 splits), all, stratified                                  |       | marginal 0.904; complete priors 0.908; incomplete priors 0.903; informative 0.033 |
| stratification (after unblinding) | HCT116 GW* (10 splits), triaged, pooled                                  |       | marginal 0.906; complete priors 0.889; incomplete priors 0.969; informative 0.166 |
| stratification (after unblinding) | HCT116 GW* (10 splits), triaged, stratified                              |       | marginal 0.920; complete priors 0.921; incomplete priors 0.926; informative 0.150 |
| stratification (after unblinding) | HEK293T GW* (10 splits), all, pooled                                     |       | marginal 0.905; complete priors 0.777; incomplete priors 0.931; informative 0.035 |
| stratification (after unblinding) | HEK293T GW* (10 splits), all, stratified                                 |       | marginal 0.898; complete priors 0.905; incomplete priors 0.897; informative 0.023 |
| stratification (after unblinding) | HEK293T GW* (10 splits), triaged, pooled                                 |       | marginal 0.903; complete priors 0.885; incomplete priors 0.945; informative 0.128 |
| stratification (after unblinding) | HEK293T GW* (10 splits), triaged, stratified                             |       | marginal 0.904; complete priors 0.895; incomplete priors 0.915; informative 0.115 |

Split: training pool 3,074, calibration 1,921, test 2,689 (triaged 1,407). Endpoints P1–P4 were fixed before the data were downloaded; stratification was chosen after unblinding. Complete priors: gene measured in all source screens of the cross-line priors.


### Part B | K562 GW locked split secondary stratification and K562-essential prior removal (`P = 3,074`, `B = 1,921`, `T = 2,689`)

| Prior regime | Subset | n (T) | n (triaged) | P1 FDP | P1 Power vs model | P2a Low1/3 vs SCP | P2b Info<0.8 | P3 Marg all/tri | P4 ρs | All-T low1/3 NCP vs SCP |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| All priors (frozen) | All T | 2689 | 1407 | 0.202 (pass) | 0.585 vs 0.131 | 0.904 vs 0.838 (pass) | 0.218 | 0.902 / 0.880 (pass) | 0.697 | 0.958 vs 0.882 |
| All priors (frozen) | With K562-ess prior | 662 | 626 | 0.118 (pass) | 0.964 vs 0.253 | 0.746 vs 0.904 (fail) | 0.470 | 0.785 / 0.813 (fail) | 0.836 | 0.715 vs 0.905 |
| All priors (frozen) | No K562-ess prior | 2027 | 781 | 0.341 (fail) | 0.315 vs 0.044 | 0.958 vs 0.831 (pass) | 0.017 | 0.940 / 0.933 (pass) | 0.496 | 0.981 vs 0.888 |
| K562-ess prior removed | All T | 2689 | 1416 | 0.205 (pass) | 0.591 vs 0.131 | 0.900 vs 0.850 (pass) | 0.195 | 0.899 / 0.895 (pass) | 0.687 | 0.960 vs 0.882 |
| K562-ess prior removed | In K562-ess (unused) | 662 | 647 | 0.144 (pass) | 0.985 vs 0.253 | 0.694 vs 0.898 (fail) | 0.394 | 0.751 / 0.818 (fail) | 0.675 | 0.588 vs 0.905 |
| K562-ess prior removed | No K562-ess prior | 2027 | 769 | 0.316 (fail) | 0.309 vs 0.044 | 0.988 vs 0.844 (pass) | 0.027 | 0.948 / 0.961 (pass) | 0.499 | 0.987 vs 0.888 |


### Part C | Stratified conformal selection (`Mond-select`) vs pooled selection (target FDR 0.20)

| Setting | Stratum rule | Method | FDP (all) | Power (all) | FDP (complete) | Power (complete) | FDP (incomplete) | Power (incomplete) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| k562_gwps_locked_all | has_k562ess | pooled | 0.202 | 0.585 | 0.118 | 0.964 | 0.341 | 0.315 |
| k562_gwps_locked_all | has_k562ess | mond_select | 0.177 | 0.545 | 0.169 | 1.000 | 0.203 | 0.220 |
| k562_gwps_locked_all | all_priors | pooled | 0.202 | 0.585 | 0.110 | 0.962 | 0.333 | 0.337 |
| k562_gwps_locked_all | all_priors | mond_select | 0.172 | 0.548 | 0.160 | 1.000 | 0.201 | 0.250 |
| k562_gwps_locked_no_k562ess | all_priors | pooled | 0.205 | 0.591 | 0.138 | 0.985 | 0.367 | 0.255 |
| k562_gwps_locked_no_k562ess | all_priors | mond_select | 0.179 | 0.540 | 0.160 | 1.000 | 0.273 | 0.146 |
| k562_gwps_30splits | all_priors | pooled | 0.203 | 0.566 | 0.116 | 0.954 | 0.319 | 0.329 |
| k562_gwps_30splits | all_priors | mond_select | 0.174 | 0.518 | 0.162 | 1.000 | 0.200 | 0.225 |
| hct116_gw_30splits | all_priors | pooled | 0.202 | 0.229 | 0.182 | 0.804 | 0.325 | 0.036 |
| hct116_gw_30splits | all_priors | mond_select | 0.200 | 0.222 | 0.199 | 0.843 | 0.186 | 0.014 |
| hek293t_gw_30splits | all_priors | pooled | 0.197 | 0.262 | 0.156 | 0.866 | 0.358 | 0.055 |
| hek293t_gw_30splits | all_priors | mond_select | 0.207 | 0.258 | 0.201 | 0.944 | 0.251 | 0.023 |


### Part D | Second pre-registered validation: Zhu et al. primary human CD4+ T cells (Donor 1 Rest, GitHub commit `50ca2f6`)

```text
Zhu D1_Rest Primary Human CD4+ T cells UNBLINDED | SHA-256=ff0ee29ee7007ed4dcdbd6cb24360e8e66d64ac61ce815cf860b8443eed9c389
P=1037, B=648 (comp=59), T=907 (comp=84, triaged=130)
Measured clone-disjoint rho_trbc median=0.047 (random-half rho_rand median=0.280)
Linear model median r on T=0.096 | Spearman(rho_tilde, rho_trbc)=0.117

### ALL (n=907, comp=84, incomp=823)
Method              Marginal    Low1/3      Comp    Incomp  Info<0.8    MedU   AUGRC
SCP                    0.870     0.901     0.917     0.865     0.000   1.109   0.457
NCP-model              0.883     0.921     0.929     0.878     0.000   1.125   0.455
NCP-nocell             0.874     0.907     0.905     0.871     0.000   1.120   0.456
Mond-prior             0.871     0.907     0.905     0.868     0.000   1.120   0.457
Rob2-prior             0.953     0.960     1.000     0.948     0.000   1.216   0.458
Mond-scale-prior       0.886     0.917     0.964     0.878     0.000   1.129   0.457
  Select model_pool  : FDP=0.500 power=0.024 n=22 | comp FDP=1.000 (n=3) | incomp FDP=0.421 (n=19)
  Select nocell_pool : FDP=0.000 power=0.000 n=0 | comp FDP=nan (n=0) | incomp FDP=nan (n=0)
  Select nocell_mond : FDP=0.000 power=0.000 n=0 | comp FDP=nan (n=0) | incomp FDP=nan (n=0)

### TRIAGED (rho_tilde>0.1) (n=130, comp=50, incomp=80)
Method              Marginal    Low1/3      Comp    Incomp  Info<0.8    MedU   AUGRC
SCP                    0.915     0.953     0.960     0.887     0.000   1.144   0.460
NCP-model              0.938     0.977     0.980     0.912     0.000   1.164   0.451
NCP-nocell             0.885     0.930     0.920     0.863     0.000   1.120   0.456
Mond-prior             0.908     0.930     0.980     0.863     0.000   1.141   0.462
Rob2-prior             0.977     1.000     1.000     0.963     0.000   1.279   0.459
Mond-scale-prior       0.892     0.953     0.920     0.875     0.000   1.152   0.454
  Select model_pool  : FDP=0.429 power=0.057 n=7 | comp FDP=0.333 (n=3) | incomp FDP=0.500 (n=4)
  Select nocell_pool : FDP=0.455 power=0.343 n=44 | comp FDP=0.333 (n=21) | incomp FDP=0.565 (n=23)
  Select nocell_mond : FDP=0.452 power=0.329 n=42 | comp FDP=0.346 (n=26) | incomp FDP=0.625 (n=16)

### E5 Cross-donor ceiling validation (D1_Rest vs D2_Rest)
  clone_disjoint_TRBC   : n=1578 slope=0.496 r=0.481 med_exp=0.000 med_obs=0.038 frac>exp+0.05=0.245 frac<exp-0.15=0.112
  random_half_inflated  : n=1578 slope=0.143 r=0.217 med_exp=0.313 med_obs=0.038 frac>exp+0.05=0.017 frac<exp-0.15=0.749

### PRE-SPECIFIED ENDPOINTS
  [FAIL] E1 Spearman(rho_tilde, rho_trbc) >= 0.35: 0.117
  [PASS] E2 Mond-prior marg>=0.87 & both strata>=0.85: marg=0.871, comp=0.905, incomp=0.868
  [FAIL] E3 Triaged Mond-prior low1/3>=0.85 & >=SCP+0.03: 0.930 vs SCP 0.953
  [FAIL] E4 Mond-select FDP<=0.25 (all & strata) & pow>=2x model: FDP=0.000 (comp=nan, incomp=nan), pow=0.000 vs 0.024
  [FAIL] E5 Cross-donor TRBC ceiling slope in [0.75, 1.15]: slope=0.496 (rand_half slope=0.143)
```


#### Secondary: 30 random re-splits of Zhu Donor 1 Rest (bounds)

| method | marg | low | comp | incomp | info |
| --- | --- | --- | --- | --- | --- |
| SCP | 0.903 | 0.928 | 0.918 | 0.901 | 0.000 |
| NCP-nocell | 0.903 | 0.923 | 0.893 | 0.904 | 0.000 |
| Mond-prior | 0.902 | 0.921 | 0.907 | 0.902 | 0.000 |
| Rob2-prior | 0.949 | 0.965 | 0.955 | 0.948 | 0.000 |


#### Secondary: 30 random re-splits of Zhu Donor 1 Rest (selection, q = 0.20)

| method | fdp | power | fdp_comp | fdp_incomp |
| --- | --- | --- | --- | --- |
| pooled | 0.059 | 0.002 | 0.400 | 0.557 |
| mond_select | 0.099 | 0.005 | 0.303 | 0.411 |


### Part E | Post-hoc positive-control companion: 4-donor donor-disjoint primary CD4+ T cells (`Rest`, `Stim8hr`, `Stim48hr`)

Note: Strictly post-hoc companion analysis using `GWCD4i.pseudobulk_merged.h5ad` (2-vs-2 donor-disjoint split, zero T-cell priors, 6 cancer-atlas priors only). Pre-registered Donor 1 resting endpoints (Part D, commit `50ca2f6`) are unchanged.

| condition | n_reps | n_targets | n_complete | ntc_rho_med | ntc_rho_ge05 | tgt_rho_med | tgt_rho_ge05 | rho_s_pred | rho_s_pred_comp | rho_s_r_rho | r_med | scp_low | mond_marg | mond_low | mond_comp | mond_incomp | mond_info | ncp_comp | ncp_incomp | sel_mod_pow | sel_mond_pow | sel_mond_fdp | sel_pool_incomp_fdp | sel_mond_incomp_fdp | sel03_mod_pow | sel03_mond_pow | sel03_mond_fdp |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Rest | 10 | 3241 | 397 | 0.055 | 0.038 | 0.168 | 0.131 | 0.131 | 0.155 | 0.229 | 0.195 | 0.906 | 0.900 | 0.905 | 0.904 | 0.899 | 0.001 | 0.884 | 0.903 | 0.003 | 0.021 | 0.205 | 0.037 | 0.000 | 0.000 | 0.013 | 0.177 |
| Stim8hr | 10 | 3210 | 479 | 0.036 | 0.016 | 0.154 | 0.117 | 0.182 | 0.185 | 0.232 | 0.206 | 0.900 | 0.903 | 0.902 | 0.918 | 0.901 | 0.001 | 0.922 | 0.897 | 0.001 | 0.009 | 0.142 | 0.160 | 0.069 | 0.001 | 0.002 | 0.069 |
| Stim48hr | 30 | 3193 | 401 | 0.039 | 0.008 | 0.145 | 0.104 | 0.143 | 0.130 | 0.297 | 0.195 | 0.910 | 0.899 | 0.908 | 0.910 | 0.898 | 0.000 | 0.868 | 0.902 | 0.002 | 0.006 | 0.099 | 0.098 | 0.087 | 0.002 | 0.002 | 0.059 |

```text
=== Post-hoc positive-control companion: Zhu et al. (2026) 4-donor donor-disjoint primary CD4+ T cells ===
Half0 donors: ['CE0008162', 'CE0006864'] | Half1 donors: ['CE0010866', 'CE0008678']
Note: Strictly post-hoc companion (NOT pre-registered; resting D1 commit 50ca2f6 remains unchanged).

--- Rest (10 splits; n=3241, complete=397) ---
NTC null median=0.055 (>=0.5: 0.038) | Target median=0.168 (>=0.5: 0.131)
rho_s(rho_t, rho_hat)=0.131 (comp=0.155) | rho_s(r, rho_hat)=0.229 | r_med=0.195
Bounds:
              marg    low   comp  incomp   info  augrc
method                                                
SCP          0.902  0.906  0.927   0.898  0.000  0.415
NCP-model    0.903  0.906  0.917   0.901  0.000  0.410
NCP-nocell   0.900  0.907  0.884   0.903  0.001  0.408
Mond-prior   0.900  0.905  0.904   0.899  0.001  0.409
Rob2-prior   0.948  0.956  0.949   0.948  0.000  0.410
Oracle-Mond  0.901  0.907  0.910   0.900  0.000  0.413
Selection (thr=med_P, q=0.20):
             thr_val    fdp  power  fdp_comp  fdp_incomp  n_sel
method                                                         
model-pool     0.193  0.113  0.003     0.029       0.117    3.6
nocell-pool    0.193  0.152  0.014     0.166       0.037   12.3
Mond-select    0.193  0.205  0.021     0.205       0.000   19.5
Selection (thr=0.30, q=0.20):
             thr_val    fdp  power  fdp_comp  fdp_incomp  n_sel
method                                                         
model-pool       0.3  0.000  0.000     0.000         0.0    0.0
nocell-pool      0.3  0.054  0.006     0.055         0.0    3.1
Mond-select      0.3  0.177  0.013     0.177         0.0   10.4

--- Stim8hr (10 splits; n=3210, complete=479) ---
NTC null median=0.036 (>=0.5: 0.016) | Target median=0.154 (>=0.5: 0.117)
rho_s(rho_t, rho_hat)=0.182 (comp=0.185) | rho_s(r, rho_hat)=0.232 | r_med=0.206
Bounds:
              marg    low   comp  incomp   info  augrc
method                                                
SCP          0.902  0.900  0.953   0.892  0.000  0.408
NCP-model    0.900  0.899  0.945   0.892  0.000  0.406
NCP-nocell   0.901  0.900  0.922   0.897  0.000  0.405
Mond-prior   0.903  0.902  0.918   0.901  0.001  0.405
Rob2-prior   0.950  0.957  0.956   0.949  0.000  0.405
Oracle-Mond  0.901  0.897  0.947   0.893  0.000  0.408
Selection (thr=med_P, q=0.20):
             thr_val    fdp  power  fdp_comp  fdp_incomp  n_sel
method                                                         
model-pool     0.211  0.050  0.001     0.000       0.050    1.0
nocell-pool    0.211  0.149  0.007     0.146       0.160    7.0
Mond-select    0.211  0.142  0.009     0.107       0.069    8.5
Selection (thr=0.30, q=0.20):
             thr_val    fdp  power  fdp_comp  fdp_incomp  n_sel
method                                                         
model-pool       0.3  0.060  0.001     0.000       0.060    1.0
nocell-pool      0.3  0.088  0.000     0.083       0.100    0.8
Mond-select      0.3  0.069  0.002     0.000       0.069    2.6

--- Stim48hr (30 splits; n=3193, complete=401) ---
NTC null median=0.039 (>=0.5: 0.008) | Target median=0.145 (>=0.5: 0.104)
rho_s(rho_t, rho_hat)=0.143 (comp=0.130) | rho_s(r, rho_hat)=0.297 | r_med=0.195
Bounds:
              marg    low   comp  incomp   info  augrc
method                                                
SCP          0.898  0.910  0.916   0.895  0.000  0.416
NCP-model    0.898  0.909  0.916   0.896  0.000  0.414
NCP-nocell   0.897  0.907  0.868   0.902  0.001  0.412
Mond-prior   0.899  0.908  0.910   0.898  0.000  0.413
Rob2-prior   0.948  0.960  0.955   0.947  0.000  0.414
Oracle-Mond  0.898  0.899  0.922   0.895  0.000  0.414
Selection (thr=med_P, q=0.20):
             thr_val    fdp  power  fdp_comp  fdp_incomp  n_sel
method                                                         
model-pool     0.199  0.051  0.002     0.031       0.053  2.067
nocell-pool    0.199  0.072  0.005     0.047       0.098  4.800
Mond-select    0.199  0.099  0.006     0.024       0.087  5.367
Selection (thr=0.30, q=0.20):
             thr_val    fdp  power  fdp_comp  fdp_incomp  n_sel
method                                                         
model-pool       0.3  0.041  0.002      0.02       0.043  1.500
nocell-pool      0.3  0.014  0.000      0.00       0.025  0.233
Mond-select      0.3  0.059  0.002      0.00       0.059  1.833
```


### Part F | Three-gene decision vignette on the held-out K562 genome-wide locked test set (`P = 3,074`, `B = 1,921`, `T = 2,689`)

| gene | decision_role | essential_lib | complete_priors | n_cells | knockdown | detectable_resp | rho_hat | ceiling | rho_tilde | r_mean | r_linear | r_c_linear | up_scp | up_ncp_pool | up_mond_prior | sel_model | sel_pool | sel_mond | cells_mult_to_05 | cells_needed_05 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| RPS19 | Actionable reliable hit (follow up / trust prediction) | True | True | 160 | 0.908 | True | 0.821 | 0.906 | 0.756 | 0.416 | 0.821 | 0.815 | 1.079 | 0.265 | 0.291 | True | True | True | — | — |
| DSG2 | Effective KD, silent target (do not blame model) | False | False | 263 | 0.981 | False | 0.026 | 0.161 | 0.040 | 0.007 | -0.007 | -0.175 | 1.079 | 1.149 | 1.123 | False | False | False | — | — |
| CENPH | Undersampled responder (increase cell depth) | True | True | 172 | 0.930 | True | 0.180 | 0.424 | 0.160 | 0.217 | 0.239 | 0.104 | 1.079 | 0.930 | 1.022 | False | True | True | 1.521 | 262.000 |
