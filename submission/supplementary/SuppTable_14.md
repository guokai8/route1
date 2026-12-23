**Supplementary Table 14 | Chemical perturbations: accuracy, conformal bounds and selection on sci-Plex3 and Tahoe-100M (5 folds over compounds or drugs, 20 splits each).**

| Screen     | Model      |   Median r |   ρs(r, replicate reliability) |   ρs(r, split-half reliability) | Method                  |   Marginal |   Lowest-reliability third |   Median bound |   Informative |   AUGRC |   Selection FDP |   Selection power |
|:-----------|:-----------|-----------:|-------------------------------:|--------------------------------:|:------------------------|-----------:|---------------------------:|---------------:|--------------:|--------:|----------------:|------------------:|
| sci-Plex3  | mean       |      0.228 |                           0.49 |                            0.55 | SCP                     |      0.906 |                      0.886 |          0.946 |          0    |   0.381 | — | — |
| sci-Plex3  | mean       |      0.228 |                           0.49 |                            0.55 | NCP-model               |      0.902 |                      0.876 |          0.969 |          0    |   0.371 | — | — |
| sci-Plex3  | mean       |      0.228 |                           0.49 |                            0.55 | NCP-prior               |      0.909 |                      0.94  |          0.965 |          0.17 |   0.351 | — | — |
| sci-Plex3  | mean       |      0.228 |                           0.49 |                            0.55 | NCP-xline               |      0.905 |                      0.943 |          0.948 |          0.19 |   0.349 | — | — |
| sci-Plex3  | mean       |      0.228 |                           0.49 |                            0.55 | Rob2-xline              |      0.949 |                      0.978 |          1.008 |          0.14 |   0.349 | — | — |
| sci-Plex3  | mean       |      0.228 |                           0.49 |                            0.55 | Oracle-Mond             |      0.905 |                      0.902 |          0.959 |          0.03 |   0.363 | — | — |
| sci-Plex3  | mean       | — | — | — | selection (model)       | — | — | — | — | — |           0.01  |             0.007 |
| sci-Plex3  | mean       | — | — | — | selection (xline)       | — | — | — | — | — |           0.163 |             0.521 |
| sci-Plex3  | target     |      0.186 |                           0.47 |                            0.52 | SCP                     |      0.906 |                      0.901 |          0.987 |          0    |   0.376 | — | — |
| sci-Plex3  | target     |      0.186 |                           0.47 |                            0.52 | NCP-model               |      0.906 |                      0.895 |          1.08  |          0.12 |   0.343 | — | — |
| sci-Plex3  | target     |      0.186 |                           0.47 |                            0.52 | NCP-prior               |      0.904 |                      0.956 |          1.049 |          0.2  |   0.331 | — | — |
| sci-Plex3  | target     |      0.186 |                           0.47 |                            0.52 | NCP-xline               |      0.905 |                      0.964 |          1.047 |          0.21 |   0.33  | — | — |
| sci-Plex3  | target     |      0.186 |                           0.47 |                            0.52 | Rob2-xline              |      0.949 |                      0.99  |          1.221 |          0.17 |   0.33  | — | — |
| sci-Plex3  | target     |      0.186 |                           0.47 |                            0.52 | Oracle-Mond             |      0.908 |                      0.899 |          1.107 |          0.12 |   0.345 | — | — |
| sci-Plex3  | target     | — | — | — | selection (model)       | — | — | — | — | — |           0.15  |             0.181 |
| sci-Plex3  | target     | — | — | — | selection (xline)       | — | — | — | — | — |           0.183 |             0.57  |
| sci-Plex3  | xline      |      0.081 |                           0.6  |                            0.62 | SCP                     |      0.896 |                      0.843 |          1.018 |          0    |   0.443 | — | — |
| sci-Plex3  | xline      |      0.081 |                           0.6  |                            0.62 | NCP-model               |      0.9   |                      0.919 |          1.047 |          0.07 |   0.419 | — | — |
| sci-Plex3  | xline      |      0.081 |                           0.6  |                            0.62 | NCP-prior               |      0.901 |                      0.922 |          1.029 |          0.11 |   0.416 | — | — |
| sci-Plex3  | xline      |      0.081 |                           0.6  |                            0.62 | NCP-xline               |      0.901 |                      0.913 |          1.022 |          0.11 |   0.416 | — | — |
| sci-Plex3  | xline      |      0.081 |                           0.6  |                            0.62 | Rob2-xline              |      0.948 |                      0.965 |          1.072 |          0.08 |   0.416 | — | — |
| sci-Plex3  | xline      |      0.081 |                           0.6  |                            0.62 | Oracle-Mond             |      0.903 |                      0.898 |          1.045 |          0.06 |   0.421 | — | — |
| sci-Plex3  | xline      | — | — | — | selection (model)       | — | — | — | — | — |           0.188 |             0.521 |
| sci-Plex3  | xline      | — | — | — | selection (xline)       | — | — | — | — | — |           0.184 |             0.66  |
| Tahoe-100M | xline_rep  |      0.52  |                           0.75 |                            0.22 | SCP                     |      0.861 |                      0.649 |          0.637 |          0.8  |   0.258 | — | — |
| Tahoe-100M | xline_rep  |      0.52  |                           0.75 |                            0.22 | NCP-xline               |      0.881 |                      0.865 |          0.578 |          0.89 |   0.22  | — | — |
| Tahoe-100M | xline_rep  |      0.52  |                           0.75 |                            0.22 | Oracle-Mond             |      0.855 |                      0.804 |          0.622 |          0.77 |   0.232 | — | — |
| Tahoe-100M | xline_rep  |      0.52  |                           0.75 |                            0.22 | GPool-SCP               |      0.884 |                      0.69  |          0.727 |          1    |   0.258 | — | — |
| Tahoe-100M | xline_rep  |      0.52  |                           0.75 |                            0.22 | GPool-NCP-xline         |      0.913 |                      0.908 |          0.61  |          0.89 |   0.22  | — | — |
| Tahoe-100M | xline_rep  |      0.52  |                           0.75 |                            0.22 | GPool-Rob2-xline        |      0.964 |                      0.979 |          0.668 |          0.81 |   0.22  | — | — |
| Tahoe-100M | xline_rep  |      0.52  |                           0.75 |                            0.22 | Sub1-SCP                |      0.881 |                      0.684 |          0.708 |          0.98 |   0.258 | — | — |
| Tahoe-100M | xline_rep  |      0.52  |                           0.75 |                            0.22 | Sub1-NCP-xline          |      0.909 |                      0.903 |          0.609 |          0.89 |   0.22  | — | — |
| Tahoe-100M | xline_rep  | — | — | — | selection (model)       | — | — | — | — | — |           0.326 |             0.231 |
| Tahoe-100M | xline_rep  | — | — | — | selection (xline)       | — | — | — | — | — |           0.22  |             0.771 |
| Tahoe-100M | xline_rep  | — | — | — | selection (model-gpool) | — | — | — | — | — |           0.068 |             0.09  |
| Tahoe-100M | xline_rep  | — | — | — | selection (xline-gpool) | — | — | — | — | — |           0.166 |             0.732 |
| Tahoe-100M | xline_same |      0.758 |                           0.18 |                            0.41 | SCP                     |      0.882 |                      0.81  |          0.36  |          1    |   0.129 | — | — |
| Tahoe-100M | xline_same |      0.758 |                           0.18 |                            0.41 | NCP-xline               |      0.882 |                      0.883 |          0.316 |          1    |   0.113 | — | — |
| Tahoe-100M | xline_same |      0.758 |                           0.18 |                            0.41 | Oracle-Mond             |      0.883 |                      0.889 |          0.35  |          1    |   0.121 | — | — |
| Tahoe-100M | xline_same |      0.758 |                           0.18 |                            0.41 | GPool-SCP               |      0.908 |                      0.845 |          0.371 |          1    |   0.129 | — | — |
| Tahoe-100M | xline_same |      0.758 |                           0.18 |                            0.41 | GPool-NCP-xline         |      0.919 |                      0.927 |          0.327 |          1    |   0.113 | — | — |
| Tahoe-100M | xline_same |      0.758 |                           0.18 |                            0.41 | GPool-Rob2-xline        |      0.966 |                      0.97  |          0.372 |          1    |   0.113 | — | — |
| Tahoe-100M | xline_same |      0.758 |                           0.18 |                            0.41 | Sub1-SCP                |      0.902 |                      0.841 |          0.367 |          1    |   0.129 | — | — |
| Tahoe-100M | xline_same |      0.758 |                           0.18 |                            0.41 | Sub1-NCP-xline          |      0.922 |                      0.928 |          0.33  |          1    |   0.113 | — | — |
| Tahoe-100M | xline_same | — | — | — | selection (model)       | — | — | — | — | — |           0.308 |             0.336 |
| Tahoe-100M | xline_same | — | — | — | selection (xline)       | — | — | — | — | — |           0.21  |             0.643 |
| Tahoe-100M | xline_same | — | — | — | selection (model-gpool) | — | — | — | — | — |           0.11  |             0.084 |
| Tahoe-100M | xline_same | — | — | — | selection (xline-gpool) | — | — | — | — | — |           0.154 |             0.53  |
| Tahoe-100M | mean       |      0.59  |                           0.15 |                           -0.03 | SCP                     |      0.877 |                      0.85  |          0.633 |          1    |   0.216 | — | — |
| Tahoe-100M | mean       |      0.59  |                           0.15 |                           -0.03 | NCP-xline               |      0.88  |                      0.88  |          0.589 |          0.9  |   0.199 | — | — |
| Tahoe-100M | mean       |      0.59  |                           0.15 |                           -0.03 | Oracle-Mond             |      0.853 |                      0.848 |          0.615 |          0.94 |   0.209 | — | — |
| Tahoe-100M | mean       |      0.59  |                           0.15 |                           -0.03 | GPool-SCP               |      0.912 |                      0.892 |          0.633 |          1    |   0.216 | — | — |
| Tahoe-100M | mean       |      0.59  |                           0.15 |                           -0.03 | GPool-NCP-xline         |      0.909 |                      0.917 |          0.614 |          0.87 |   0.199 | — | — |
| Tahoe-100M | mean       |      0.59  |                           0.15 |                           -0.03 | GPool-Rob2-xline        |      0.971 |                      0.98  |          0.704 |          0.71 |   0.199 | — | — |
| Tahoe-100M | mean       |      0.59  |                           0.15 |                           -0.03 | Sub1-SCP                |      0.907 |                      0.881 |          0.629 |          1    |   0.216 | — | — |
| Tahoe-100M | mean       |      0.59  |                           0.15 |                           -0.03 | Sub1-NCP-xline          |      0.909 |                      0.916 |          0.615 |          0.86 |   0.199 | — | — |
| Tahoe-100M | mean       | — | — | — | selection (model)       | — | — | — | — | — |           0.068 |             0.052 |
| Tahoe-100M | mean       | — | — | — | selection (xline)       | — | — | — | — | — |           0.275 |             0.294 |
| Tahoe-100M | mean       | — | — | — | selection (model-gpool) | — | — | — | — | — |           0.259 |             0.023 |
| Tahoe-100M | mean       | — | — | — | selection (xline-gpool) | — | — | — | — | — |           0.076 |             0.091 |

Reliability is the correlation between replicate wells (Spearman–Brown corrected for sci-Plex3, whose observed response averages both wells). GPool-, calibration on the training pool with CDF pooling over conditions (Dunn et al. 2023). Tahoe: 108 drug–dose conditions with two wells; xline_same uses the same well as the observation and is shown as a leakage control.
