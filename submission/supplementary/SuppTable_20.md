**Supplementary Table 20 | Deep models retrained on fold 0 with default settings (K562, 218–219 test perturbations).**

| Version                                                        |   n |   Median r |   Median r_c |   ρs(r, ρ̂) |   ρs(confidence, r) | AUGRC confidence / random   |
|:---------------------------------------------------------------|----:|-----------:|-------------:|------------:|--------------------:|:----------------------------|
| GEARS, original (10 epochs, ≤ 50 cells per perturbation)       | 218 |      0.329 |        0.219 |        0.55 |               -0.45 | 0.348 / 0.319               |
| GEARS, default 20 epochs, ≤ 50 cells                           | 218 |      0.346 |        0.222 |        0.52 |               -0.49 | 0.351 / 0.319               |
| GEARS, default 20 epochs, all cells                            | 218 |      0.336 |        0.206 |        0.5  |               -0.58 | 0.355 / 0.317               |
| scGPT, original (attention dropout 0, ≤ 10 epochs)             | 219 |      0.321 |        0.119 |        0.53 |               -0.25 | 0.353 / 0.335               |
| scGPT, official schedule (attention dropout 0.2, 15 epochs)    | 219 |      0.302 |        0.105 |        0.5  |               -0.43 | 0.362 / 0.336               |
| scGPT, official settings, all cells (6 epochs, early stopping) | 219 |      0.254 |        0.172 |        0.43 |               -0.41 | 0.387 / 0.361               |


