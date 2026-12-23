**Supplementary Table 17 | Conformal selection for model-specific targets (linear model and mean baseline; FDR 0.2; 30 splits per shift).**

| Cell line   | Shift       | Features           | Target                                         |     FDP |   FDP MC s.e. |   Power |   Power MC s.e. |   Selected |
|:------------|:------------|:-------------------|:-----------------------------------------------|--------:|--------------:|--------:|----------------:|-----------:|
| K562        | random      | model-side         | r (observed)                                   |   0.189 |         0.027 |   0.108 |           0.009 |     29.3   |
| K562        | random      | model-side         | centred r_c                                    |   0.167 |         0.021 |   0.105 |           0.01  |     26.4   |
| K562        | random      | model-side         | r_linear − r_mean                              |   0.189 |         0.02  |   0.115 |           0.01  |     29.8   |
| K562        | random      | model-side         | r / √ρ̂ (disattenuated)                        |   0.167 |         0.022 |   0.097 |           0.009 |     24.6   |
| K562        | random      | model-side         | r of the mean baseline                         |   0.135 |         0.027 |   0.033 |           0.009 |      9.6   |
| K562        | random      | model-side         | r on half 0, evaluated on half 1               |   0.203 |         0.027 |   0.1   |           0.008 |     27.2   |
| K562        | random      | model-side         | r on half 0                                    |   0.186 |         0.024 |   0.103 |           0.008 |     27.2   |
| K562        | random      | prospective priors | r (observed)                                   |   0.185 |         0.009 |   0.718 |           0.012 |    178.2   |
| K562        | random      | prospective priors | centred r_c                                    |   0.184 |         0.011 |   0.309 |           0.013 |     76.8   |
| K562        | random      | prospective priors | r_linear − r_mean                              |   0.204 |         0.012 |   0.254 |           0.012 |     65.9   |
| K562        | random      | prospective priors | r / √ρ̂ (disattenuated)                        |   0.176 |         0.007 |   0.519 |           0.014 |    128     |
| K562        | random      | prospective priors | r of the mean baseline                         |   0.19  |         0.008 |   0.667 |           0.013 |    166     |
| K562        | random      | prospective priors | r on half 0, evaluated on half 1               |   0.184 |         0.009 |   0.708 |           0.014 |    176.9   |
| K562        | random      | prospective priors | r on half 0                                    |   0.189 |         0.009 |   0.711 |           0.013 |    176.9   |
| K562        | random      | model-side         | Jaccard(selected, linear vs mean)              | — | — | — | — |      0.13  |
| K562        | random      | model-side         | fraction of selected with r_c > 0              | — | — | — | — |      0.833 |
| K562        | random      | model-side         | fraction of selected beating the mean baseline | — | — | — | — |      0.828 |
| K562        | random      | model-side         | fraction of all test beating the mean baseline | — | — | — | — |      0.56  |
| K562        | random      | prospective priors | Jaccard(selected, linear vs mean)              | — | — | — | — |      0.828 |
| K562        | random      | prospective priors | fraction of selected with r_c > 0              | — | — | — | — |      0.73  |
| K562        | random      | prospective priors | fraction of selected beating the mean baseline | — | — | — | — |      0.648 |
| K562        | random      | prospective priors | fraction of all test beating the mean baseline | — | — | — | — |      0.56  |
| K562        | tilt_rho1.2 | model-side         | r (observed)                                   |   0.224 |         0.059 |   0.029 |           0.008 |      4.7   |
| K562        | tilt_rho1.2 | model-side         | centred r_c                                    |   0.198 |         0.05  |   0.034 |           0.012 |     12.4   |
| K562        | tilt_rho1.2 | model-side         | r_linear − r_mean                              |   0.158 |         0.04  |   0.03  |           0.009 |      8     |
| K562        | tilt_rho1.2 | model-side         | r / √ρ̂ (disattenuated)                        |   0.222 |         0.053 |   0.023 |           0.006 |      5.8   |
| K562        | tilt_rho1.2 | model-side         | r of the mean baseline                         |   0.123 |         0.052 |   0.014 |           0.01  |      3.2   |
| K562        | tilt_rho1.2 | model-side         | r on half 0, evaluated on half 1               |   0.295 |         0.061 |   0.032 |           0.008 |      5.9   |
| K562        | tilt_rho1.2 | model-side         | r on half 0                                    |   0.295 |         0.061 |   0.031 |           0.007 |      5.9   |
| K562        | tilt_rho1.2 | prospective priors | r (observed)                                   |   0.178 |         0.028 |   0.133 |           0.021 |     11.5   |
| K562        | tilt_rho1.2 | prospective priors | centred r_c                                    |   0.045 |         0.014 |   0.023 |           0.006 |      4     |
| K562        | tilt_rho1.2 | prospective priors | r_linear − r_mean                              |   0.067 |         0.024 |   0.025 |           0.006 |      4.5   |
| K562        | tilt_rho1.2 | prospective priors | r / √ρ̂ (disattenuated)                        |   0.171 |         0.027 |   0.08  |           0.011 |     12.3   |
| K562        | tilt_rho1.2 | prospective priors | r of the mean baseline                         |   0.21  |         0.038 |   0.121 |           0.024 |     12.4   |
| K562        | tilt_rho1.2 | prospective priors | r on half 0, evaluated on half 1               |   0.125 |         0.029 |   0.104 |           0.023 |      8.7   |
| K562        | tilt_rho1.2 | prospective priors | r on half 0                                    |   0.119 |         0.029 |   0.102 |           0.022 |      8.7   |
| K562        | tilt_rho1.2 | model-side         | Jaccard(selected, linear vs mean)              | — | — | — | — |      0.013 |
| K562        | tilt_rho1.2 | model-side         | fraction of all test beating the mean baseline | — | — | — | — |      0.505 |
| K562        | tilt_rho1.2 | prospective priors | Jaccard(selected, linear vs mean)              | — | — | — | — |      0.212 |
| K562        | tilt_rho1.2 | prospective priors | fraction of all test beating the mean baseline | — | — | — | — |      0.505 |
| K562        | tilt_rho1.2 | prospective priors | fraction of selected with r_c > 0              | — | — | — | — |      0.833 |
| K562        | tilt_rho1.2 | prospective priors | fraction of selected beating the mean baseline | — | — | — | — |      0.792 |
| K562        | tilt_rho1.2 | model-side         | fraction of selected with r_c > 0              | — | — | — | — |      0.6   |
| K562        | tilt_rho1.2 | model-side         | fraction of selected beating the mean baseline | — | — | — | — |      0.626 |
| RPE1        | random      | model-side         | r (observed)                                   |   0.202 |         0.018 |   0.111 |           0.01  |     28.9   |
| RPE1        | random      | model-side         | centred r_c                                    |   0.188 |         0.017 |   0.109 |           0.01  |     28.3   |
| RPE1        | random      | model-side         | r_linear − r_mean                              |   0.179 |         0.031 |   0.046 |           0.008 |     12.6   |
| RPE1        | random      | model-side         | r / √ρ̂ (disattenuated)                        |   0.189 |         0.02  |   0.133 |           0.018 |     36     |
| RPE1        | random      | model-side         | r of the mean baseline                         |   0.122 |         0.027 |   0.033 |           0.007 |      9.4   |
| RPE1        | random      | model-side         | r on half 0, evaluated on half 1               |   0.16  |         0.019 |   0.091 |           0.01  |     22.7   |
| RPE1        | random      | model-side         | r on half 0                                    |   0.175 |         0.02  |   0.088 |           0.01  |     22.7   |
| RPE1        | random      | prospective priors | r (observed)                                   |   0.194 |         0.007 |   0.737 |           0.01  |    182.5   |
| RPE1        | random      | prospective priors | centred r_c                                    |   0.195 |         0.01  |   0.442 |           0.014 |    111.5   |
| RPE1        | random      | prospective priors | r_linear − r_mean                              |   0.187 |         0.017 |   0.132 |           0.007 |     33.5   |
| RPE1        | random      | prospective priors | r / √ρ̂ (disattenuated)                        |   0.203 |         0.009 |   0.595 |           0.015 |    151     |
| RPE1        | random      | prospective priors | r of the mean baseline                         |   0.193 |         0.008 |   0.681 |           0.014 |    168.4   |
| RPE1        | random      | prospective priors | r on half 0, evaluated on half 1               |   0.21  |         0.007 |   0.751 |           0.012 |    189.2   |
| RPE1        | random      | prospective priors | r on half 0                                    |   0.206 |         0.006 |   0.753 |           0.01  |    189.2   |
| RPE1        | random      | model-side         | Jaccard(selected, linear vs mean)              | — | — | — | — |      0.167 |
| RPE1        | random      | model-side         | fraction of selected with r_c > 0              | — | — | — | — |      0.835 |
| RPE1        | random      | model-side         | fraction of selected beating the mean baseline | — | — | — | — |      0.764 |
| RPE1        | random      | model-side         | fraction of all test beating the mean baseline | — | — | — | — |      0.541 |
| RPE1        | random      | prospective priors | Jaccard(selected, linear vs mean)              | — | — | — | — |      0.867 |
| RPE1        | random      | prospective priors | fraction of selected with r_c > 0              | — | — | — | — |      0.787 |
| RPE1        | random      | prospective priors | fraction of selected beating the mean baseline | — | — | — | — |      0.623 |
| RPE1        | random      | prospective priors | fraction of all test beating the mean baseline | — | — | — | — |      0.541 |
| RPE1        | tilt_rho1.2 | model-side         | r (observed)                                   |   0.38  |         0.063 |   0.055 |           0.011 |     11.1   |
| RPE1        | tilt_rho1.2 | model-side         | centred r_c                                    |   0.209 |         0.046 |   0.022 |           0.005 |      5.9   |
| RPE1        | tilt_rho1.2 | model-side         | r_linear − r_mean                              |   0.089 |         0.035 |   0.009 |           0.003 |      2.6   |
| RPE1        | tilt_rho1.2 | model-side         | r / √ρ̂ (disattenuated)                        |   0.242 |         0.048 |   0.047 |           0.011 |     11.4   |
| RPE1        | tilt_rho1.2 | model-side         | r of the mean baseline                         |   0.063 |         0.035 |   0.009 |           0.005 |      1.3   |
| RPE1        | tilt_rho1.2 | model-side         | r on half 0, evaluated on half 1               |   0.389 |         0.064 |   0.063 |           0.012 |     11.4   |
| RPE1        | tilt_rho1.2 | model-side         | r on half 0                                    |   0.393 |         0.065 |   0.062 |           0.012 |     11.4   |
| RPE1        | tilt_rho1.2 | prospective priors | r (observed)                                   |   0.194 |         0.038 |   0.137 |           0.028 |     11.1   |
| RPE1        | tilt_rho1.2 | prospective priors | centred r_c                                    |   0.225 |         0.025 |   0.063 |           0.01  |     12.5   |
| RPE1        | tilt_rho1.2 | prospective priors | r_linear − r_mean                              |   0.108 |         0.027 |   0.024 |           0.004 |      5.3   |
| RPE1        | tilt_rho1.2 | prospective priors | r / √ρ̂ (disattenuated)                        |   0.115 |         0.019 |   0.111 |           0.017 |     16.1   |
| RPE1        | tilt_rho1.2 | prospective priors | r of the mean baseline                         |   0.148 |         0.037 |   0.067 |           0.016 |      5.3   |
| RPE1        | tilt_rho1.2 | prospective priors | r on half 0, evaluated on half 1               |   0.198 |         0.036 |   0.145 |           0.031 |     12     |
| RPE1        | tilt_rho1.2 | prospective priors | r on half 0                                    |   0.182 |         0.034 |   0.155 |           0.033 |     12     |
| RPE1        | tilt_rho1.2 | model-side         | Jaccard(selected, linear vs mean)              | — | — | — | — |      0.034 |
| RPE1        | tilt_rho1.2 | model-side         | fraction of all test beating the mean baseline | — | — | — | — |      0.508 |
| RPE1        | tilt_rho1.2 | prospective priors | Jaccard(selected, linear vs mean)              | — | — | — | — |      0.201 |
| RPE1        | tilt_rho1.2 | prospective priors | fraction of selected with r_c > 0              | — | — | — | — |      0.65  |
| RPE1        | tilt_rho1.2 | prospective priors | fraction of selected beating the mean baseline | — | — | — | — |      0.702 |
| RPE1        | tilt_rho1.2 | prospective priors | fraction of all test beating the mean baseline | — | — | — | — |      0.508 |
| RPE1        | tilt_rho1.2 | model-side         | fraction of selected with r_c > 0              | — | — | — | — |      0.531 |
| RPE1        | tilt_rho1.2 | model-side         | fraction of selected beating the mean baseline | — | — | — | — |      0.743 |
| HepG2       | random      | model-side         | r (observed)                                   |   0.147 |         0.02  |   0.084 |           0.01  |     21.1   |
| HepG2       | random      | model-side         | centred r_c                                    |   0.168 |         0.022 |   0.065 |           0.009 |     17     |
| HepG2       | random      | model-side         | r_linear − r_mean                              |   0.178 |         0.021 |   0.071 |           0.01  |     18.7   |
| HepG2       | random      | model-side         | r / √ρ̂ (disattenuated)                        |   0.185 |         0.026 |   0.081 |           0.01  |     22.5   |
| HepG2       | random      | model-side         | r of the mean baseline                         |   0.116 |         0.021 |   0.05  |           0.008 |     12.7   |
| HepG2       | random      | model-side         | r on half 0, evaluated on half 1               |   0.191 |         0.02  |   0.095 |           0.009 |     24.6   |
| HepG2       | random      | model-side         | r on half 0                                    |   0.176 |         0.018 |   0.096 |           0.009 |     24.6   |
| HepG2       | random      | prospective priors | r (observed)                                   |   0.189 |         0.007 |   0.765 |           0.012 |    191.7   |
| HepG2       | random      | prospective priors | centred r_c                                    |   0.206 |         0.007 |   0.368 |           0.017 |     94.6   |
| HepG2       | random      | prospective priors | r_linear − r_mean                              |   0.217 |         0.02  |   0.196 |           0.014 |     52.4   |
| HepG2       | random      | prospective priors | r / √ρ̂ (disattenuated)                        |   0.193 |         0.01  |   0.598 |           0.015 |    151.3   |
| HepG2       | random      | prospective priors | r of the mean baseline                         |   0.191 |         0.007 |   0.761 |           0.014 |    190.6   |
| HepG2       | random      | prospective priors | r on half 0, evaluated on half 1               |   0.193 |         0.007 |   0.742 |           0.012 |    185.3   |
| HepG2       | random      | prospective priors | r on half 0                                    |   0.192 |         0.008 |   0.736 |           0.012 |    185.3   |
| HepG2       | random      | model-side         | Jaccard(selected, linear vs mean)              | — | — | — | — |      0.218 |
| HepG2       | random      | model-side         | fraction of all test beating the mean baseline | — | — | — | — |      0.585 |
| HepG2       | random      | prospective priors | Jaccard(selected, linear vs mean)              | — | — | — | — |      0.915 |
| HepG2       | random      | prospective priors | fraction of selected with r_c > 0              | — | — | — | — |      0.741 |
| HepG2       | random      | prospective priors | fraction of selected beating the mean baseline | — | — | — | — |      0.661 |
| HepG2       | random      | prospective priors | fraction of all test beating the mean baseline | — | — | — | — |      0.585 |
| HepG2       | random      | model-side         | fraction of selected with r_c > 0              | — | — | — | — |      0.809 |
| HepG2       | random      | model-side         | fraction of selected beating the mean baseline | — | — | — | — |      0.792 |
| HepG2       | tilt_rho1.2 | model-side         | r (observed)                                   |   0.141 |         0.055 |   0.015 |           0.007 |      2.8   |
| HepG2       | tilt_rho1.2 | model-side         | centred r_c                                    |   0.077 |         0.037 |   0.005 |           0.003 |      1.8   |
| HepG2       | tilt_rho1.2 | model-side         | r_linear − r_mean                              |   0.039 |         0.023 |   0.003 |           0.002 |      1     |
| HepG2       | tilt_rho1.2 | model-side         | r / √ρ̂ (disattenuated)                        |   0.066 |         0.031 |   0.013 |           0.008 |      3.1   |
| HepG2       | tilt_rho1.2 | model-side         | r of the mean baseline                         |   0.223 |         0.064 |   0.024 |           0.008 |      4     |
| HepG2       | tilt_rho1.2 | model-side         | r on half 0, evaluated on half 1               |   0.163 |         0.058 |   0.015 |           0.005 |      2.5   |
| HepG2       | tilt_rho1.2 | model-side         | r on half 0                                    |   0.166 |         0.058 |   0.015 |           0.006 |      2.5   |
| HepG2       | tilt_rho1.2 | prospective priors | r (observed)                                   |   0.117 |         0.026 |   0.251 |           0.03  |     12.9   |
| HepG2       | tilt_rho1.2 | prospective priors | centred r_c                                    |   0.055 |         0.022 |   0.021 |           0.008 |      4     |
| HepG2       | tilt_rho1.2 | prospective priors | r_linear − r_mean                              |   0.008 |         0.008 |   0.004 |           0.003 |      0.7   |
| HepG2       | tilt_rho1.2 | prospective priors | r / √ρ̂ (disattenuated)                        |   0.114 |         0.022 |   0.059 |           0.008 |      8.2   |
| HepG2       | tilt_rho1.2 | prospective priors | r of the mean baseline                         |   0.086 |         0.019 |   0.154 |           0.024 |      7.1   |
| HepG2       | tilt_rho1.2 | prospective priors | r on half 0, evaluated on half 1               |   0.143 |         0.025 |   0.101 |           0.018 |      5.8   |
| HepG2       | tilt_rho1.2 | prospective priors | r on half 0                                    |   0.098 |         0.027 |   0.117 |           0.019 |      5.8   |
| HepG2       | tilt_rho1.2 | model-side         | Jaccard(selected, linear vs mean)              | — | — | — | — |      0.006 |
| HepG2       | tilt_rho1.2 | model-side         | fraction of all test beating the mean baseline | — | — | — | — |      0.532 |
| HepG2       | tilt_rho1.2 | prospective priors | Jaccard(selected, linear vs mean)              | — | — | — | — |      0.423 |
| HepG2       | tilt_rho1.2 | prospective priors | fraction of selected with r_c > 0              | — | — | — | — |      0.847 |
| HepG2       | tilt_rho1.2 | prospective priors | fraction of selected beating the mean baseline | — | — | — | — |      0.803 |
| HepG2       | tilt_rho1.2 | prospective priors | fraction of all test beating the mean baseline | — | — | — | — |      0.532 |
| HepG2       | tilt_rho1.2 | model-side         | fraction of selected with r_c > 0              | — | — | — | — |      0.423 |
| HepG2       | tilt_rho1.2 | model-side         | fraction of selected beating the mean baseline | — | — | — | — |      0.391 |
| Jurkat      | random      | model-side         | r (observed)                                   |   0.199 |         0.023 |   0.102 |           0.014 |     28     |
| Jurkat      | random      | model-side         | centred r_c                                    |   0.196 |         0.019 |   0.116 |           0.011 |     30.2   |
| Jurkat      | random      | model-side         | r_linear − r_mean                              |   0.183 |         0.025 |   0.077 |           0.011 |     22     |
| Jurkat      | random      | model-side         | r / √ρ̂ (disattenuated)                        |   0.222 |         0.027 |   0.069 |           0.011 |     19.8   |
| Jurkat      | random      | model-side         | r of the mean baseline                         |   0.115 |         0.028 |   0.025 |           0.007 |      6.9   |
| Jurkat      | random      | model-side         | r on half 0, evaluated on half 1               |   0.198 |         0.022 |   0.097 |           0.012 |     26.1   |
| Jurkat      | random      | model-side         | r on half 0                                    |   0.193 |         0.022 |   0.097 |           0.011 |     26.1   |
| Jurkat      | random      | prospective priors | r (observed)                                   |   0.204 |         0.008 |   0.636 |           0.017 |    161.2   |
| Jurkat      | random      | prospective priors | centred r_c                                    |   0.209 |         0.011 |   0.334 |           0.018 |     87.5   |
| Jurkat      | random      | prospective priors | r_linear − r_mean                              |   0.185 |         0.019 |   0.172 |           0.012 |     44.9   |
| Jurkat      | random      | prospective priors | r / √ρ̂ (disattenuated)                        |   0.211 |         0.01  |   0.436 |           0.028 |    113.5   |
| Jurkat      | random      | prospective priors | r of the mean baseline                         |   0.21  |         0.007 |   0.648 |           0.014 |    165     |
| Jurkat      | random      | prospective priors | r on half 0, evaluated on half 1               |   0.197 |         0.007 |   0.617 |           0.017 |    155.6   |
| Jurkat      | random      | prospective priors | r on half 0                                    |   0.206 |         0.008 |   0.612 |           0.017 |    155.6   |
| Jurkat      | random      | model-side         | Jaccard(selected, linear vs mean)              | — | — | — | — |      0.123 |
| Jurkat      | random      | model-side         | fraction of selected with r_c > 0              | — | — | — | — |      0.806 |
| Jurkat      | random      | model-side         | fraction of selected beating the mean baseline | — | — | — | — |      0.745 |
| Jurkat      | random      | model-side         | fraction of all test beating the mean baseline | — | — | — | — |      0.543 |
| Jurkat      | random      | prospective priors | Jaccard(selected, linear vs mean)              | — | — | — | — |      0.843 |
| Jurkat      | random      | prospective priors | fraction of selected with r_c > 0              | — | — | — | — |      0.683 |
| Jurkat      | random      | prospective priors | fraction of selected beating the mean baseline | — | — | — | — |      0.589 |
| Jurkat      | random      | prospective priors | fraction of all test beating the mean baseline | — | — | — | — |      0.543 |
| Jurkat      | tilt_rho1.2 | model-side         | r (observed)                                   |   0.151 |         0.053 |   0.022 |           0.007 |      4     |
| Jurkat      | tilt_rho1.2 | model-side         | centred r_c                                    |   0.118 |         0.03  |   0.043 |           0.012 |     11.8   |
| Jurkat      | tilt_rho1.2 | model-side         | r_linear − r_mean                              |   0.111 |         0.038 |   0.015 |           0.007 |      5.4   |
| Jurkat      | tilt_rho1.2 | model-side         | r / √ρ̂ (disattenuated)                        |   0.104 |         0.04  |   0.009 |           0.004 |      3.1   |
| Jurkat      | tilt_rho1.2 | model-side         | r of the mean baseline                         |   0.026 |         0.026 |   0.004 |           0.004 |      0.9   |
| Jurkat      | tilt_rho1.2 | model-side         | r on half 0, evaluated on half 1               |   0.166 |         0.06  |   0.014 |           0.005 |      3.7   |
| Jurkat      | tilt_rho1.2 | model-side         | r on half 0                                    |   0.144 |         0.053 |   0.018 |           0.007 |      3.7   |
| Jurkat      | tilt_rho1.2 | prospective priors | r (observed)                                   |   0.314 |         0.051 |   0.128 |           0.023 |     15.3   |
| Jurkat      | tilt_rho1.2 | prospective priors | centred r_c                                    |   0.117 |         0.026 |   0.085 |           0.024 |     21.8   |
| Jurkat      | tilt_rho1.2 | prospective priors | r_linear − r_mean                              |   0.145 |         0.034 |   0.029 |           0.008 |      8.1   |
| Jurkat      | tilt_rho1.2 | prospective priors | r / √ρ̂ (disattenuated)                        |   0.294 |         0.026 |   0.137 |           0.018 |     28.7   |
| Jurkat      | tilt_rho1.2 | prospective priors | r of the mean baseline                         |   0.291 |         0.055 |   0.124 |           0.027 |     15.5   |
| Jurkat      | tilt_rho1.2 | prospective priors | r on half 0, evaluated on half 1               |   0.245 |         0.051 |   0.091 |           0.018 |     10     |
| Jurkat      | tilt_rho1.2 | prospective priors | r on half 0                                    |   0.238 |         0.05  |   0.091 |           0.018 |     10     |
| Jurkat      | tilt_rho1.2 | model-side         | Jaccard(selected, linear vs mean)              | — | — | — | — |      0.006 |
| Jurkat      | tilt_rho1.2 | model-side         | fraction of all test beating the mean baseline | — | — | — | — |      0.507 |
| Jurkat      | tilt_rho1.2 | prospective priors | Jaccard(selected, linear vs mean)              | — | — | — | — |      0.225 |
| Jurkat      | tilt_rho1.2 | prospective priors | fraction of selected with r_c > 0              | — | — | — | — |      0.709 |
| Jurkat      | tilt_rho1.2 | prospective priors | fraction of selected beating the mean baseline | — | — | — | — |      0.58  |
| Jurkat      | tilt_rho1.2 | prospective priors | fraction of all test beating the mean baseline | — | — | — | — |      0.507 |
| Jurkat      | tilt_rho1.2 | model-side         | fraction of selected with r_c > 0              | — | — | — | — |      0.699 |
| Jurkat      | tilt_rho1.2 | model-side         | fraction of selected beating the mean baseline | — | — | — | — |      0.584 |
| HCT116*     | random      | model-side         | r (observed)                                   |   0.176 |         0.024 |   0.081 |           0.013 |     22.4   |
| HCT116*     | random      | model-side         | centred r_c                                    |   0.195 |         0.022 |   0.129 |           0.02  |     34.5   |
| HCT116*     | random      | model-side         | r_linear − r_mean                              |   0.169 |         0.026 |   0.085 |           0.011 |     23     |
| HCT116*     | random      | model-side         | r / √ρ̂ (disattenuated)                        |   0.193 |         0.024 |   0.094 |           0.012 |     25.2   |
| HCT116*     | random      | model-side         | r of the mean baseline                         |   0.119 |         0.027 |   0.029 |           0.007 |      8.3   |
| HCT116*     | random      | model-side         | r on half 0, evaluated on half 1               |   0.174 |         0.026 |   0.077 |           0.011 |     20.9   |
| HCT116*     | random      | model-side         | r on half 0                                    |   0.191 |         0.028 |   0.076 |           0.012 |     20.9   |
| HCT116*     | random      | prospective priors | r (observed)                                   |   0.185 |         0.009 |   0.683 |           0.014 |    170.1   |
| HCT116*     | random      | prospective priors | centred r_c                                    |   0.184 |         0.01  |   0.446 |           0.021 |    111.7   |
| HCT116*     | random      | prospective priors | r_linear − r_mean                              |   0.176 |         0.016 |   0.18  |           0.011 |     46.2   |
| HCT116*     | random      | prospective priors | r / √ρ̂ (disattenuated)                        |   0.176 |         0.01  |   0.634 |           0.016 |    156.2   |
| HCT116*     | random      | prospective priors | r of the mean baseline                         |   0.196 |         0.008 |   0.701 |           0.013 |    176.1   |
| HCT116*     | random      | prospective priors | r on half 0, evaluated on half 1               |   0.197 |         0.01  |   0.617 |           0.015 |    155.1   |
| HCT116*     | random      | prospective priors | r on half 0                                    |   0.191 |         0.009 |   0.623 |           0.014 |    155.1   |
| HCT116*     | random      | model-side         | Jaccard(selected, linear vs mean)              | — | — | — | — |      0.141 |
| HCT116*     | random      | model-side         | fraction of selected with r_c > 0              | — | — | — | — |      0.718 |
| HCT116*     | random      | model-side         | fraction of selected beating the mean baseline | — | — | — | — |      0.807 |
| HCT116*     | random      | model-side         | fraction of all test beating the mean baseline | — | — | — | — |      0.538 |
| HCT116*     | random      | prospective priors | Jaccard(selected, linear vs mean)              | — | — | — | — |      0.891 |
| HCT116*     | random      | prospective priors | fraction of selected with r_c > 0              | — | — | — | — |      0.681 |
| HCT116*     | random      | prospective priors | fraction of selected beating the mean baseline | — | — | — | — |      0.601 |
| HCT116*     | random      | prospective priors | fraction of all test beating the mean baseline | — | — | — | — |      0.538 |
| HCT116*     | tilt_rho1.2 | model-side         | r (observed)                                   |   0.43  |         0.057 |   0.062 |           0.013 |     14.3   |
| HCT116*     | tilt_rho1.2 | model-side         | centred r_c                                    |   0.326 |         0.045 |   0.098 |           0.021 |     27.4   |
| HCT116*     | tilt_rho1.2 | model-side         | r_linear − r_mean                              |   0.139 |         0.035 |   0.023 |           0.007 |      7     |
| HCT116*     | tilt_rho1.2 | model-side         | r / √ρ̂ (disattenuated)                        |   0.383 |         0.049 |   0.048 |           0.008 |     14.5   |
| HCT116*     | tilt_rho1.2 | model-side         | r of the mean baseline                         |   0.322 |         0.07  |   0.025 |           0.007 |      7.6   |
| HCT116*     | tilt_rho1.2 | model-side         | r on half 0, evaluated on half 1               |   0.359 |         0.058 |   0.058 |           0.013 |     12.5   |
| HCT116*     | tilt_rho1.2 | model-side         | r on half 0                                    |   0.378 |         0.059 |   0.049 |           0.01  |     12.5   |
| HCT116*     | tilt_rho1.2 | prospective priors | r (observed)                                   |   0.411 |         0.02  |   0.413 |           0.025 |     55.7   |
| HCT116*     | tilt_rho1.2 | prospective priors | centred r_c                                    |   0.185 |         0.03  |   0.163 |           0.028 |     35.6   |
| HCT116*     | tilt_rho1.2 | prospective priors | r_linear − r_mean                              |   0.106 |         0.029 |   0.018 |           0.005 |      4.8   |
| HCT116*     | tilt_rho1.2 | prospective priors | r / √ρ̂ (disattenuated)                        |   0.27  |         0.017 |   0.285 |           0.025 |     52.5   |
| HCT116*     | tilt_rho1.2 | prospective priors | r of the mean baseline                         |   0.405 |         0.023 |   0.414 |           0.03  |     55.8   |
| HCT116*     | tilt_rho1.2 | prospective priors | r on half 0, evaluated on half 1               |   0.426 |         0.019 |   0.282 |           0.026 |     40.7   |
| HCT116*     | tilt_rho1.2 | prospective priors | r on half 0                                    |   0.364 |         0.018 |   0.296 |           0.025 |     40.7   |
| HCT116*     | tilt_rho1.2 | model-side         | Jaccard(selected, linear vs mean)              | — | — | — | — |      0.109 |
| HCT116*     | tilt_rho1.2 | model-side         | fraction of all test beating the mean baseline | — | — | — | — |      0.499 |
| HCT116*     | tilt_rho1.2 | prospective priors | Jaccard(selected, linear vs mean)              | — | — | — | — |      0.721 |
| HCT116*     | tilt_rho1.2 | prospective priors | fraction of selected with r_c > 0              | — | — | — | — |      0.578 |
| HCT116*     | tilt_rho1.2 | prospective priors | fraction of selected beating the mean baseline | — | — | — | — |      0.556 |
| HCT116*     | tilt_rho1.2 | prospective priors | fraction of all test beating the mean baseline | — | — | — | — |      0.499 |
| HCT116*     | tilt_rho1.2 | model-side         | fraction of selected with r_c > 0              | — | — | — | — |      0.36  |
| HCT116*     | tilt_rho1.2 | model-side         | fraction of selected beating the mean baseline | — | — | — | — |      0.665 |
| HEK293T*    | random      | model-side         | r (observed)                                   |   0.199 |         0.024 |   0.068 |           0.008 |     19.2   |
| HEK293T*    | random      | model-side         | centred r_c                                    |   0.19  |         0.019 |   0.116 |           0.014 |     31.1   |
| HEK293T*    | random      | model-side         | r_linear − r_mean                              |   0.173 |         0.023 |   0.076 |           0.007 |     20.4   |
| HEK293T*    | random      | model-side         | r / √ρ̂ (disattenuated)                        |   0.187 |         0.022 |   0.074 |           0.007 |     19.9   |
| HEK293T*    | random      | model-side         | r of the mean baseline                         |   0.18  |         0.03  |   0.052 |           0.008 |     15     |
| HEK293T*    | random      | model-side         | r on half 0, evaluated on half 1               |   0.196 |         0.023 |   0.06  |           0.008 |     16.8   |
| HEK293T*    | random      | model-side         | r on half 0                                    |   0.195 |         0.023 |   0.061 |           0.008 |     16.8   |
| HEK293T*    | random      | prospective priors | r (observed)                                   |   0.195 |         0.006 |   0.721 |           0.013 |    183.2   |
| HEK293T*    | random      | prospective priors | centred r_c                                    |   0.18  |         0.013 |   0.263 |           0.018 |     67.3   |
| HEK293T*    | random      | prospective priors | r_linear − r_mean                              |   0.141 |         0.022 |   0.086 |           0.008 |     22     |
| HEK293T*    | random      | prospective priors | r / √ρ̂ (disattenuated)                        |   0.194 |         0.008 |   0.662 |           0.012 |    166.9   |
| HEK293T*    | random      | prospective priors | r of the mean baseline                         |   0.195 |         0.007 |   0.714 |           0.012 |    180.4   |
| HEK293T*    | random      | prospective priors | r on half 0, evaluated on half 1               |   0.194 |         0.01  |   0.672 |           0.014 |    170.9   |
| HEK293T*    | random      | prospective priors | r on half 0                                    |   0.196 |         0.01  |   0.67  |           0.015 |    170.9   |
| HEK293T*    | random      | model-side         | Jaccard(selected, linear vs mean)              | — | — | — | — |      0.304 |
| HEK293T*    | random      | model-side         | fraction of all test beating the mean baseline | — | — | — | — |      0.504 |
| HEK293T*    | random      | prospective priors | Jaccard(selected, linear vs mean)              | — | — | — | — |      0.898 |
| HEK293T*    | random      | prospective priors | fraction of selected with r_c > 0              | — | — | — | — |      0.649 |
| HEK293T*    | random      | prospective priors | fraction of selected beating the mean baseline | — | — | — | — |      0.534 |
| HEK293T*    | random      | prospective priors | fraction of all test beating the mean baseline | — | — | — | — |      0.504 |
| HEK293T*    | random      | model-side         | fraction of selected with r_c > 0              | — | — | — | — |      0.756 |
| HEK293T*    | random      | model-side         | fraction of selected beating the mean baseline | — | — | — | — |      0.84  |
| HEK293T*    | tilt_rho1.2 | model-side         | r (observed)                                   |   0.335 |         0.054 |   0.057 |           0.01  |     12.8   |
| HEK293T*    | tilt_rho1.2 | model-side         | centred r_c                                    |   0.258 |         0.036 |   0.084 |           0.013 |     23.6   |
| HEK293T*    | tilt_rho1.2 | model-side         | r_linear − r_mean                              |   0.099 |         0.029 |   0.021 |           0.005 |      6.5   |
| HEK293T*    | tilt_rho1.2 | model-side         | r / √ρ̂ (disattenuated)                        |   0.334 |         0.048 |   0.032 |           0.005 |      8.5   |
| HEK293T*    | tilt_rho1.2 | model-side         | r of the mean baseline                         |   0.269 |         0.057 |   0.036 |           0.009 |      8.7   |
| HEK293T*    | tilt_rho1.2 | model-side         | r on half 0, evaluated on half 1               |   0.342 |         0.056 |   0.041 |           0.007 |      9.8   |
| HEK293T*    | tilt_rho1.2 | model-side         | r on half 0                                    |   0.345 |         0.055 |   0.044 |           0.008 |      9.8   |
| HEK293T*    | tilt_rho1.2 | prospective priors | r (observed)                                   |   0.337 |         0.019 |   0.423 |           0.03  |     62.1   |
| HEK293T*    | tilt_rho1.2 | prospective priors | centred r_c                                    |   0.196 |         0.017 |   0.207 |           0.023 |     50.6   |
| HEK293T*    | tilt_rho1.2 | prospective priors | r_linear − r_mean                              |   0.118 |         0.029 |   0.024 |           0.006 |      7.5   |
| HEK293T*    | tilt_rho1.2 | prospective priors | r / √ρ̂ (disattenuated)                        |   0.137 |         0.015 |   0.204 |           0.023 |     33.9   |
| HEK293T*    | tilt_rho1.2 | prospective priors | r of the mean baseline                         |   0.337 |         0.02  |   0.443 |           0.029 |     63.8   |
| HEK293T*    | tilt_rho1.2 | prospective priors | r on half 0, evaluated on half 1               |   0.311 |         0.022 |   0.289 |           0.029 |     44.9   |
| HEK293T*    | tilt_rho1.2 | prospective priors | r on half 0                                    |   0.33  |         0.024 |   0.299 |           0.03  |     44.9   |
| HEK293T*    | tilt_rho1.2 | model-side         | Jaccard(selected, linear vs mean)              | — | — | — | — |      0.17  |
| HEK293T*    | tilt_rho1.2 | model-side         | fraction of all test beating the mean baseline | — | — | — | — |      0.457 |
| HEK293T*    | tilt_rho1.2 | prospective priors | Jaccard(selected, linear vs mean)              | — | — | — | — |      0.701 |
| HEK293T*    | tilt_rho1.2 | prospective priors | fraction of all test beating the mean baseline | — | — | — | — |      0.457 |
| HEK293T*    | tilt_rho1.2 | model-side         | fraction of selected with r_c > 0              | — | — | — | — |      0.496 |
| HEK293T*    | tilt_rho1.2 | model-side         | fraction of selected beating the mean baseline | — | — | — | — |      0.682 |
| HEK293T*    | tilt_rho1.2 | prospective priors | fraction of selected with r_c > 0              | — | — | — | — |      0.604 |
| HEK293T*    | tilt_rho1.2 | prospective priors | fraction of selected beating the mean baseline | — | — | — | — |      0.477 |

Good prediction: target above its training-pool median. Rows with Target = Jaccard / fraction report the value in the Selected column.
