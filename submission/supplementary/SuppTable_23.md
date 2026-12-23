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


### Part B | K562 GW locked split secondary stratification and K562-essential prior removal

```text
锁定检验的次要分析（冻结划分；P 3,074、B 1,921、T 2,689）。分层 = 测试扰动的基因是否在 K562 essential 筛选中测过。
终点判定线与预注册相同；子集内的终点只作描述（样本量不同，未预设）。

### A 冻结输出（全部先验来源；预先指定）
全部 T（n = 2689，分诊 1407）：P1 达到 FDP 0.202 功效 0.585 对 0.131；P2a 达到 0.904 对 SCP 0.838；P2b 达到 0.218；P3 达到 0.902 / 0.880；P4 达到 0.697；全部靶点低档 NCP-nocell 0.958 对 SCP 0.882
有 K562 essential 先验（n = 662，分诊 626）：P1 达到 FDP 0.118 功效 0.964 对 0.253；P2a 未达到 0.746 对 SCP 0.904；P2b 达到 0.470；P3 未达到 0.785 / 0.813；P4 达到 0.836；全部靶点低档 NCP-nocell 0.715 对 SCP 0.905
无 K562 essential 先验（n = 2027，分诊 781）：P1 未达到 FDP 0.341 功效 0.315 对 0.044；P2a 达到 0.958 对 SCP 0.831；P2b 未达到 0.017；P3 达到 0.940 / 0.933；P4 未达到 0.496；全部靶点低档 NCP-nocell 0.981 对 SCP 0.888

### B 去掉 K562 essential 先验来源（同一划分；揭盲后分析）
全部 T（n = 2689，分诊 1416）：P1 达到 FDP 0.205 功效 0.591 对 0.131；P2a 达到 0.900 对 SCP 0.850；P2b 达到 0.195；P3 达到 0.899 / 0.895；P4 达到 0.687；全部靶点低档 NCP-nocell 0.960 对 SCP 0.882
有 K562 essential 先验（但未使用）（n = 662，分诊 647）：P1 达到 FDP 0.144 功效 0.985 对 0.253；P2a 未达到 0.694 对 SCP 0.898；P2b 达到 0.394；P3 未达到 0.751 / 0.818；P4 达到 0.675；全部靶点低档 NCP-nocell 0.588 对 SCP 0.905
无 K562 essential 先验（n = 2027，分诊 769）：P1 未达到 FDP 0.316 功效 0.309 对 0.044；P2a 达到 0.988 对 SCP 0.844；P2b 未达到 0.027；P3 达到 0.948 / 0.961；P4 未达到 0.499；全部靶点低档 NCP-nocell 0.987 对 SCP 0.888
```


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
