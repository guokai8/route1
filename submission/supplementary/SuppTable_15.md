**Supplementary Table 15 | Reliability-aware bounds versus generic adaptive conformal methods (random splits, 30 per screen; linear model).**

| Cell line   | Method                                                                    |   Marginal |   Lowest-reliability third |   Median bound |   Informative |   AUGRC |
|:------------|:--------------------------------------------------------------------------|-----------:|---------------------------:|---------------:|--------------:|--------:|
| K562        | Standard split conformal                                                  |      0.904 |                      0.767 |          1.002 |          0    |   0.359 |
| K562        | Normalized, model-side difficulty                                         |      0.906 |                      0.798 |          1.036 |          0.06 |   0.348 |
| K562        | Conformalized quantile regression, model-side                             |      0.908 |                      0.779 |          1.007 |          0.02 |   0.35  |
| K562        | Mondrian by cell-count tertile                                            |      0.906 |                      0.771 |          1.006 |          0    |   0.347 |
| K562        | Reliability-aware, pooled (NCP-nocell)                                    |      0.892 |                      0.882 |          0.955 |          0.28 |   0.311 |
| K562        | Reliability-aware, stratified by prior availability (Mond-prior; primary) |      0.892 |                      0.883 |          0.956 |          0.28 |   0.311 |
| K562        | Oracle: tertiles of measured reliability                                  |      0.91  |                      0.909 |          0.962 |          0.19 |   0.315 |
| RPE1        | Standard split conformal                                                  |      0.899 |                      0.761 |          0.984 |          0    |   0.244 |
| RPE1        | Normalized, model-side difficulty                                         |      0.905 |                      0.775 |          0.984 |          0.17 |   0.227 |
| RPE1        | Conformalized quantile regression, model-side                             |      0.899 |                      0.761 |          0.993 |          0.1  |   0.232 |
| RPE1        | Mondrian by cell-count tertile                                            |      0.898 |                      0.749 |          0.935 |          0.34 |   0.205 |
| RPE1        | Reliability-aware, pooled (NCP-nocell)                                    |      0.901 |                      0.828 |          0.705 |          0.59 |   0.182 |
| RPE1        | Reliability-aware, stratified by prior availability (Mond-prior; primary) |      0.904 |                      0.831 |          0.709 |          0.59 |   0.182 |
| RPE1        | Oracle: tertiles of measured reliability                                  |      0.899 |                      0.896 |          0.781 |          0.52 |   0.192 |
| HepG2       | Standard split conformal                                                  |      0.902 |                      0.784 |          1.034 |          0    |   0.334 |
| HepG2       | Normalized, model-side difficulty                                         |      0.899 |                      0.786 |          1.068 |          0.07 |   0.322 |
| HepG2       | Conformalized quantile regression, model-side                             |      0.902 |                      0.787 |          1.049 |          0.03 |   0.326 |
| HepG2       | Mondrian by cell-count tertile                                            |      0.904 |                      0.789 |          1.038 |          0    |   0.343 |
| HepG2       | Reliability-aware, pooled (NCP-nocell)                                    |      0.899 |                      0.878 |          0.957 |          0.33 |   0.275 |
| HepG2       | Reliability-aware, stratified by prior availability (Mond-prior; primary) |      0.902 |                      0.884 |          0.959 |          0.33 |   0.275 |
| HepG2       | Oracle: tertiles of measured reliability                                  |      0.9   |                      0.888 |          1.016 |          0.31 |   0.282 |
| Jurkat      | Standard split conformal                                                  |      0.906 |                      0.783 |          1.011 |          0    |   0.352 |
| Jurkat      | Normalized, model-side difficulty                                         |      0.902 |                      0.796 |          1.016 |          0.04 |   0.34  |
| Jurkat      | Conformalized quantile regression, model-side                             |      0.902 |                      0.777 |          1.012 |          0.02 |   0.342 |
| Jurkat      | Mondrian by cell-count tertile                                            |      0.907 |                      0.78  |          1.014 |          0    |   0.35  |
| Jurkat      | Reliability-aware, pooled (NCP-nocell)                                    |      0.9   |                      0.852 |          0.914 |          0.29 |   0.308 |
| Jurkat      | Reliability-aware, stratified by prior availability (Mond-prior; primary) |      0.903 |                      0.855 |          0.92  |          0.29 |   0.308 |
| Jurkat      | Oracle: tertiles of measured reliability                                  |      0.908 |                      0.909 |          0.976 |          0.2  |   0.311 |
| HCT116*     | Standard split conformal                                                  |      0.911 |                      0.852 |          1.063 |          0    |   0.411 |
| HCT116*     | Normalized, model-side difficulty                                         |      0.904 |                      0.844 |          1.105 |          0.06 |   0.394 |
| HCT116*     | Conformalized quantile regression, model-side                             |      0.908 |                      0.839 |          1.063 |          0    |   0.398 |
| HCT116*     | Mondrian by cell-count tertile                                            |      0.912 |                      0.844 |          1.052 |          0    |   0.399 |
| HCT116*     | Reliability-aware, pooled (NCP-nocell)                                    |      0.903 |                      0.903 |          1.103 |          0.17 |   0.368 |
| HCT116*     | Reliability-aware, stratified by prior availability (Mond-prior; primary) |      0.905 |                      0.907 |          1.1   |          0.16 |   0.368 |
| HCT116*     | Oracle: tertiles of measured reliability                                  |      0.911 |                      0.897 |          1.091 |          0.08 |   0.377 |
| HEK293T*    | Standard split conformal                                                  |      0.906 |                      0.834 |          1.04  |          0    |   0.424 |
| HEK293T*    | Normalized, model-side difficulty                                         |      0.907 |                      0.847 |          1.057 |          0.04 |   0.416 |
| HEK293T*    | Conformalized quantile regression, model-side                             |      0.907 |                      0.843 |          1.047 |          0.01 |   0.416 |
| HEK293T*    | Mondrian by cell-count tertile                                            |      0.909 |                      0.835 |          1.043 |          0    |   0.415 |
| HEK293T*    | Reliability-aware, pooled (NCP-nocell)                                    |      0.893 |                      0.885 |          1.036 |          0.13 |   0.391 |
| HEK293T*    | Reliability-aware, stratified by prior availability (Mond-prior; primary) |      0.897 |                      0.889 |          1.038 |          0.12 |   0.391 |
| HEK293T*    | Oracle: tertiles of measured reliability                                  |      0.909 |                      0.915 |          1.048 |          0.04 |   0.399 |

Generic methods use only information available to any conformal wrapper (model-side signals, cell count); they correspond to the quantile-regression and subgroup-conditional variants used by ConfPert and Gallone et al. (2026).
