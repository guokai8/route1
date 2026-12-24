**Supplementary Table 6 | Conformal coverage under alternative error definitions (random splits, 30 per screen).**

| Error   | Cell line   | Method       |   Marginal |   Lowest-reliability third |   Middle third |   Highest-reliability third |
|:--------|:------------|:-------------|-----------:|---------------------------:|---------------:|----------------------------:|
| 1 − r_c | K562        | SCP          |      0.907 |                      0.9   |          0.897 |                       0.925 |
| 1 − r_c | K562        | NCP-xline    |      0.897 |                      0.939 |          0.916 |                       0.837 |
| 1 − r_c | K562        | Oracle-Mond  |      0.906 |                      0.914 |          0.904 |                       0.9   |
| 1 − r_c | RPE1        | SCP          |      0.901 |                      0.762 |          0.956 |                       0.984 |
| 1 − r_c | RPE1        | NCP-xline    |      0.897 |                      0.85  |          0.905 |                       0.936 |
| 1 − r_c | RPE1        | Oracle-Mond  |      0.905 |                      0.893 |          0.913 |                       0.908 |
| 1 − r_c | HepG2       | SCP          |      0.9   |                      0.833 |          0.919 |                       0.949 |
| 1 − r_c | HepG2       | NCP-xline    |      0.906 |                      0.914 |          0.932 |                       0.873 |
| 1 − r_c | HepG2       | Oracle-Mond  |      0.904 |                      0.913 |          0.902 |                       0.898 |
| 1 − r_c | Jurkat      | SCP          |      0.899 |                      0.881 |          0.898 |                       0.917 |
| 1 − r_c | Jurkat      | NCP-xline    |      0.892 |                      0.898 |          0.89  |                       0.886 |
| 1 − r_c | Jurkat      | Oracle-Mond  |      0.899 |                      0.89  |          0.894 |                       0.911 |
| MSE     | K562        | SCP          |      0.889 |                      0.963 |          0.936 |                       0.766 |
| MSE     | K562        | NCP-xline    |      0.895 |                      0.981 |          0.97  |                       0.732 |
| MSE     | K562        | Mondrian-eff |      0.899 |                      0.975 |          0.953 |                       0.767 |
| MSE     | K562        | Oracle-Mond  |      0.899 |                      0.895 |          0.906 |                       0.895 |
| MSE     | RPE1        | SCP          |      0.903 |                      0.928 |          0.927 |                       0.856 |
| MSE     | RPE1        | NCP-xline    |      0.903 |                      0.955 |          0.952 |                       0.803 |
| MSE     | RPE1        | Mondrian-eff |      0.907 |                      0.945 |          0.959 |                       0.821 |
| MSE     | RPE1        | Oracle-Mond  |      0.907 |                      0.905 |          0.908 |                       0.908 |
| MSE     | HepG2       | SCP          |      0.901 |                      0.944 |          0.94  |                       0.823 |
| MSE     | HepG2       | NCP-xline    |      0.896 |                      0.974 |          0.974 |                       0.745 |
| MSE     | HepG2       | Mondrian-eff |      0.901 |                      0.973 |          0.965 |                       0.767 |
| MSE     | HepG2       | Oracle-Mond  |      0.899 |                      0.893 |          0.907 |                       0.898 |
| MSE     | Jurkat      | SCP          |      0.898 |                      0.918 |          0.928 |                       0.848 |
| MSE     | Jurkat      | NCP-xline    |      0.896 |                      0.975 |          0.961 |                       0.75  |
| MSE     | Jurkat      | Mondrian-eff |      0.897 |                      0.976 |          0.942 |                       0.772 |
| MSE     | Jurkat      | Oracle-Mond  |      0.901 |                      0.909 |          0.895 |                       0.9   |

Mondrian-eff, normalized scores calibrated within tertiles of effect size predicted before screening (computed for MSE only).


### Part B | Scale-invariant non-Pearson error metrics (nMSE and cosine distance) vs unnormalized MSE (30 splits per screen)

| screen | error | method | marginal | low | mid | high | info_lt_08 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| k562 | mse | SCP | 0.906 | 0.971 | 0.942 | 0.801 | 1.000 |
| k562 | mse | NCP-model | 0.907 | 0.970 | 0.943 | 0.803 | 1.000 |
| k562 | mse | NCP-nocell | 0.905 | 0.900 | 0.929 | 0.885 | 1.000 |
| k562 | mse | Mond-prior | 0.904 | 0.901 | 0.928 | 0.884 | 1.000 |
| k562 | mse | Oracle-Mond | 0.908 | 0.905 | 0.909 | 0.908 | 1.000 |
| k562 | nmse | SCP | 0.898 | 0.751 | 0.950 | 0.996 | 0.000 |
| k562 | nmse | NCP-model | 0.901 | 0.761 | 0.951 | 0.994 | 0.021 |
| k562 | nmse | NCP-nocell | 0.903 | 0.811 | 0.919 | 0.981 | 0.031 |
| k562 | nmse | Mond-prior | 0.904 | 0.813 | 0.921 | 0.982 | 0.031 |
| k562 | nmse | Oracle-Mond | 0.909 | 0.909 | 0.910 | 0.908 | 0.033 |
| k562 | cos_err | SCP | 0.895 | 0.760 | 0.943 | 0.986 | 0.000 |
| k562 | cos_err | NCP-model | 0.900 | 0.787 | 0.933 | 0.985 | 0.055 |
| k562 | cos_err | NCP-nocell | 0.898 | 0.880 | 0.881 | 0.934 | 0.272 |
| k562 | cos_err | Mond-prior | 0.898 | 0.881 | 0.880 | 0.934 | 0.272 |
| k562 | cos_err | Oracle-Mond | 0.901 | 0.901 | 0.899 | 0.902 | 0.205 |
| rpe1 | mse | SCP | 0.905 | 0.935 | 0.926 | 0.853 | 1.000 |
| rpe1 | mse | NCP-model | 0.902 | 0.931 | 0.926 | 0.849 | 1.000 |
| rpe1 | mse | NCP-nocell | 0.905 | 0.928 | 0.927 | 0.862 | 1.000 |
| rpe1 | mse | Mond-prior | 0.905 | 0.927 | 0.929 | 0.861 | 1.000 |
| rpe1 | mse | Oracle-Mond | 0.905 | 0.907 | 0.910 | 0.898 | 1.000 |
| rpe1 | nmse | SCP | 0.896 | 0.715 | 0.985 | 0.992 | 0.000 |
| rpe1 | nmse | NCP-model | 0.899 | 0.725 | 0.983 | 0.992 | 0.000 |
| rpe1 | nmse | NCP-nocell | 0.902 | 0.773 | 0.956 | 0.979 | 0.033 |
| rpe1 | nmse | Mond-prior | 0.903 | 0.774 | 0.957 | 0.980 | 0.035 |
| rpe1 | nmse | Oracle-Mond | 0.904 | 0.901 | 0.911 | 0.899 | 0.088 |
| rpe1 | cos_err | SCP | 0.894 | 0.751 | 0.955 | 0.978 | 0.000 |
| rpe1 | cos_err | NCP-model | 0.897 | 0.772 | 0.948 | 0.973 | 0.174 |
| rpe1 | cos_err | NCP-nocell | 0.905 | 0.837 | 0.931 | 0.948 | 0.574 |
| rpe1 | cos_err | Mond-prior | 0.905 | 0.837 | 0.933 | 0.947 | 0.570 |
| rpe1 | cos_err | Oracle-Mond | 0.907 | 0.914 | 0.903 | 0.903 | 0.491 |
| hepg2 | mse | SCP | 0.903 | 0.949 | 0.948 | 0.813 | 1.000 |
| hepg2 | mse | NCP-model | 0.903 | 0.952 | 0.944 | 0.814 | 1.000 |
| hepg2 | mse | NCP-nocell | 0.900 | 0.945 | 0.920 | 0.837 | 1.000 |
| hepg2 | mse | Mond-prior | 0.902 | 0.947 | 0.923 | 0.838 | 1.000 |
| hepg2 | mse | Oracle-Mond | 0.905 | 0.900 | 0.918 | 0.898 | 1.000 |
| hepg2 | nmse | SCP | 0.897 | 0.782 | 0.918 | 0.992 | 0.000 |
| hepg2 | nmse | NCP-model | 0.897 | 0.786 | 0.917 | 0.989 | 0.017 |
| hepg2 | nmse | NCP-nocell | 0.902 | 0.834 | 0.899 | 0.973 | 0.043 |
| hepg2 | nmse | Mond-prior | 0.902 | 0.832 | 0.901 | 0.972 | 0.043 |
| hepg2 | nmse | Oracle-Mond | 0.902 | 0.905 | 0.897 | 0.904 | 0.041 |
| hepg2 | cos_err | SCP | 0.894 | 0.767 | 0.925 | 0.991 | 0.000 |
| hepg2 | cos_err | NCP-model | 0.892 | 0.778 | 0.918 | 0.981 | 0.066 |
| hepg2 | cos_err | NCP-nocell | 0.906 | 0.877 | 0.910 | 0.931 | 0.336 |
| hepg2 | cos_err | Mond-prior | 0.908 | 0.879 | 0.910 | 0.933 | 0.333 |
| hepg2 | cos_err | Oracle-Mond | 0.901 | 0.903 | 0.898 | 0.903 | 0.320 |
| jurkat | mse | SCP | 0.900 | 0.917 | 0.935 | 0.848 | 1.000 |
| jurkat | mse | NCP-model | 0.903 | 0.916 | 0.938 | 0.853 | 1.000 |
| jurkat | mse | NCP-nocell | 0.901 | 0.895 | 0.932 | 0.876 | 1.000 |
| jurkat | mse | Mond-prior | 0.902 | 0.899 | 0.930 | 0.878 | 1.000 |
| jurkat | mse | Oracle-Mond | 0.905 | 0.904 | 0.907 | 0.904 | 1.000 |
| jurkat | nmse | SCP | 0.907 | 0.793 | 0.934 | 0.992 | 0.000 |
| jurkat | nmse | NCP-model | 0.904 | 0.792 | 0.930 | 0.989 | 0.008 |
| jurkat | nmse | NCP-nocell | 0.904 | 0.832 | 0.902 | 0.977 | 0.027 |
| jurkat | nmse | Mond-prior | 0.905 | 0.830 | 0.911 | 0.975 | 0.027 |
| jurkat | nmse | Oracle-Mond | 0.905 | 0.906 | 0.906 | 0.902 | 0.025 |
| jurkat | cos_err | SCP | 0.901 | 0.773 | 0.936 | 0.992 | 0.000 |
| jurkat | cos_err | NCP-model | 0.899 | 0.782 | 0.929 | 0.986 | 0.046 |
| jurkat | cos_err | NCP-nocell | 0.903 | 0.847 | 0.910 | 0.952 | 0.278 |
| jurkat | cos_err | Mond-prior | 0.904 | 0.846 | 0.912 | 0.953 | 0.280 |
| jurkat | cos_err | Oracle-Mond | 0.905 | 0.902 | 0.905 | 0.908 | 0.232 |
| hct116 | mse | SCP | 0.903 | 0.935 | 0.919 | 0.855 | 1.000 |
| hct116 | mse | NCP-model | 0.901 | 0.924 | 0.914 | 0.864 | 1.000 |
| hct116 | mse | NCP-nocell | 0.900 | 0.851 | 0.911 | 0.939 | 1.000 |
| hct116 | mse | Mond-prior | 0.902 | 0.854 | 0.913 | 0.939 | 1.000 |
| hct116 | mse | Oracle-Mond | 0.903 | 0.917 | 0.894 | 0.898 | 1.000 |
| hct116 | nmse | SCP | 0.894 | 0.820 | 0.874 | 0.986 | 0.000 |
| hct116 | nmse | NCP-model | 0.896 | 0.825 | 0.880 | 0.981 | 0.001 |
| hct116 | nmse | NCP-nocell | 0.900 | 0.846 | 0.870 | 0.982 | 0.012 |
| hct116 | nmse | Mond-prior | 0.902 | 0.852 | 0.870 | 0.982 | 0.011 |
| hct116 | nmse | Oracle-Mond | 0.898 | 0.890 | 0.900 | 0.901 | 0.014 |
| hct116 | cos_err | SCP | 0.895 | 0.822 | 0.875 | 0.989 | 0.000 |
| hct116 | cos_err | NCP-model | 0.893 | 0.842 | 0.864 | 0.971 | 0.058 |
| hct116 | cos_err | NCP-nocell | 0.897 | 0.898 | 0.859 | 0.933 | 0.166 |
| hct116 | cos_err | Mond-prior | 0.901 | 0.902 | 0.862 | 0.937 | 0.161 |
| hct116 | cos_err | Oracle-Mond | 0.898 | 0.894 | 0.892 | 0.908 | 0.080 |
| hek293t | mse | SCP | 0.901 | 0.881 | 0.907 | 0.915 | 1.000 |
| hek293t | mse | NCP-model | 0.901 | 0.879 | 0.907 | 0.918 | 1.000 |
| hek293t | mse | NCP-nocell | 0.896 | 0.818 | 0.917 | 0.957 | 1.000 |
| hek293t | mse | Mond-prior | 0.896 | 0.821 | 0.915 | 0.955 | 1.000 |
| hek293t | mse | Oracle-Mond | 0.905 | 0.901 | 0.916 | 0.898 | 1.000 |
| hek293t | nmse | SCP | 0.900 | 0.838 | 0.884 | 0.980 | 0.000 |
| hek293t | nmse | NCP-model | 0.901 | 0.841 | 0.886 | 0.979 | 0.000 |
| hek293t | nmse | NCP-nocell | 0.900 | 0.866 | 0.875 | 0.961 | 0.002 |
| hek293t | nmse | Mond-prior | 0.902 | 0.867 | 0.876 | 0.962 | 0.002 |
| hek293t | nmse | Oracle-Mond | 0.903 | 0.912 | 0.895 | 0.903 | 0.002 |
| hek293t | cos_err | SCP | 0.899 | 0.814 | 0.916 | 0.972 | 0.000 |
| hek293t | cos_err | NCP-model | 0.895 | 0.817 | 0.900 | 0.971 | 0.034 |
| hek293t | cos_err | NCP-nocell | 0.895 | 0.870 | 0.883 | 0.931 | 0.120 |
| hek293t | cos_err | Mond-prior | 0.897 | 0.874 | 0.886 | 0.934 | 0.121 |
| hek293t | cos_err | Oracle-Mond | 0.900 | 0.903 | 0.890 | 0.905 | 0.039 |


### Part C | Centred `r_c` silent-gene artifact vs projection orthogonalization (`y_perp`)

| screen | subset | metric | n | rho_gt_01 | ceil_gt_05 | ceil_med | r_med | r_gt_ceil_005 | spearman_r_rho |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| k562 | all | raw_r | 1868 | 0.820 | 0.654 | 0.647 | 0.260 | 0.014 | 0.793 |
| k562 | all | centred_rc | 1868 | 0.963 | 0.785 | 0.657 | 0.070 | 0.001 | 0.322 |
| k562 | all | centred_rc_respmean | 1868 | 0.963 | 0.785 | 0.657 | 0.206 | 0.008 | -0.090 |
| k562 | all | ortho_yperp | 1868 | 0.807 | 0.622 | 0.604 | 0.049 | 0.003 | 0.331 |
| k562 | silent_rho_le_0.1 | raw_r | 337 | 0.000 | 0.000 | 0.222 | 0.038 | 0.077 | 0.090 |
| k562 | silent_rho_le_0.1 | centred_rc | 337 | 0.849 | 0.383 | 0.462 | 0.012 | 0.003 | 0.102 |
| k562 | silent_rho_le_0.1 | centred_rc_respmean | 337 | 0.849 | 0.383 | 0.462 | 0.330 | 0.042 | 0.450 |
| k562 | silent_rho_le_0.1 | ortho_yperp | 337 | 0.021 | 0.000 | 0.213 | 0.003 | 0.018 | -0.010 |
| rpe1 | all | raw_r | 2102 | 0.947 | 0.879 | 0.830 | 0.612 | 0.019 | 0.691 |
| rpe1 | all | centred_rc | 2102 | 0.979 | 0.924 | 0.818 | 0.126 | 0.007 | -0.013 |
| rpe1 | all | centred_rc_respmean | 2102 | 0.979 | 0.924 | 0.818 | 0.154 | 0.005 | 0.090 |
| rpe1 | all | ortho_yperp | 2102 | 0.911 | 0.745 | 0.672 | 0.042 | 0.007 | 0.117 |
| rpe1 | silent_rho_le_0.1 | raw_r | 112 | 0.000 | 0.000 | 0.198 | 0.053 | 0.232 | -0.099 |
| rpe1 | silent_rho_le_0.1 | centred_rc | 112 | 0.946 | 0.938 | 0.833 | -0.226 | 0.009 | 0.118 |
| rpe1 | silent_rho_le_0.1 | centred_rc_respmean | 112 | 0.946 | 0.938 | 0.833 | 0.203 | 0.009 | 0.267 |
| rpe1 | silent_rho_le_0.1 | ortho_yperp | 112 | 0.143 | 0.000 | 0.219 | 0.008 | 0.045 | -0.161 |
| k562_gwps | all | raw_r | 7684 | 0.503 | 0.293 | 0.318 | 0.067 | 0.035 | 0.584 |
| k562_gwps | all | centred_rc | 7684 | 0.638 | 0.298 | 0.378 | 0.102 | 0.037 | 0.082 |
| k562_gwps | all | centred_rc_respmean | 7684 | 0.638 | 0.298 | 0.378 | 0.288 | 0.352 | -0.229 |
| k562_gwps | all | ortho_yperp | 7684 | 0.480 | 0.264 | 0.306 | 0.021 | 0.023 | 0.144 |
| k562_gwps | silent_rho_le_0.1 | raw_r | 3821 | 0.000 | 0.000 | 0.192 | 0.012 | 0.070 | 0.012 |
| k562_gwps | silent_rho_le_0.1 | centred_rc | 3821 | 0.307 | 0.001 | 0.269 | 0.123 | 0.074 | 0.317 |
| k562_gwps | silent_rho_le_0.1 | centred_rc_respmean | 3821 | 0.307 | 0.001 | 0.269 | 0.350 | 0.681 | 0.595 |
| k562_gwps | silent_rho_le_0.1 | ortho_yperp | 3821 | 0.015 | 0.000 | 0.188 | 0.014 | 0.047 | -0.011 |
| hct116_gw | all | raw_r | 10812 | 0.262 | 0.121 | 0.207 | 0.030 | 0.063 | 0.302 |
| hct116_gw | all | centred_rc | 10812 | 0.296 | 0.118 | 0.232 | 0.052 | 0.092 | 0.138 |
| hct116_gw | all | centred_rc_respmean | 10812 | 0.296 | 0.118 | 0.232 | 0.297 | 0.583 | -0.046 |
| hct116_gw | all | ortho_yperp | 10812 | 0.246 | 0.107 | 0.200 | 0.013 | 0.046 | 0.082 |
| hct116_gw | silent_rho_le_0.1 | raw_r | 7978 | 0.000 | 0.000 | 0.151 | 0.018 | 0.086 | 0.013 |
| hct116_gw | silent_rho_le_0.1 | centred_rc | 7978 | 0.059 | 0.000 | 0.179 | 0.052 | 0.124 | 0.178 |
| hct116_gw | silent_rho_le_0.1 | centred_rc_respmean | 7978 | 0.059 | 0.000 | 0.179 | 0.319 | 0.763 | 0.334 |
| hct116_gw | silent_rho_le_0.1 | ortho_yperp | 7978 | 0.010 | 0.000 | 0.148 | 0.011 | 0.062 | -0.007 |
| hek293t_gw | all | raw_r | 10835 | 0.294 | 0.085 | 0.257 | 0.028 | 0.015 | 0.293 |
| hek293t_gw | all | centred_rc | 10835 | 0.316 | 0.081 | 0.268 | 0.036 | 0.021 | 0.116 |
| hek293t_gw | all | centred_rc_respmean | 10835 | 0.316 | 0.081 | 0.268 | 0.193 | 0.220 | -0.066 |
| hek293t_gw | all | ortho_yperp | 10835 | 0.266 | 0.067 | 0.251 | 0.010 | 0.010 | 0.052 |
| hek293t_gw | silent_rho_le_0.1 | raw_r | 7647 | 0.000 | 0.000 | 0.220 | 0.020 | 0.021 | 0.026 |
| hek293t_gw | silent_rho_le_0.1 | centred_rc | 7647 | 0.052 | 0.000 | 0.231 | 0.035 | 0.030 | 0.095 |
| hek293t_gw | silent_rho_le_0.1 | centred_rc_respmean | 7647 | 0.052 | 0.000 | 0.231 | 0.208 | 0.309 | 0.264 |
| hek293t_gw | silent_rho_le_0.1 | ortho_yperp | 7647 | 0.007 | 0.000 | 0.217 | 0.009 | 0.014 | -0.023 |


### Part D | Single-cell distributional metrics (PCA-50 unbiased Energy distance, RBF-MMD², top-200 HVG 1-Wasserstein)

```text
=== Single-Cell Distributional Metrics (GEARS 5-fold, PCA-50 unbiased Energy & RBF-MMD^2, top-200 HVG 1-Wasserstein) ===

--- Correlations with Reliability ---
screen    n  sp_rhoE_rho  sp_eE_rho  sp_nE_rho  sp_nE_rhoE  sp_nM_rho  sp_nW1_rho  sp_unc_neg_nE
  K562 1087        0.416      0.687     -0.388      -0.273     -0.367      -0.587         -0.058
  RPE1 1534        0.400      0.486     -0.475      -0.317     -0.498      -0.668         -0.035

--- Exchangeable Within-Fold Conformal Bounds (100 splits, target 0.90) ---
screen     metric      method  marg   low  high  augrc
  K562 raw_Energy         SCP 0.909 0.982 0.773  0.683
  K562 raw_Energy   NCP-model 0.907 0.994 0.783  0.568
  K562 raw_Energy  Mond-prior 0.904 0.986 0.821  0.480
  K562 raw_Energy  Rob2-prior 0.951 0.998 0.898  0.480
  K562 raw_Energy Oracle-Mond 0.913 0.910 0.917  0.491
  K562    nEnergy         SCP 0.909 0.804 0.984  0.478
  K562    nEnergy   NCP-model 0.909 0.812 0.975  0.426
  K562    nEnergy  Mond-prior 0.914 0.820 0.970  0.369
  K562    nEnergy  Rob2-prior 0.959 0.896 0.995  0.369
  K562    nEnergy Oracle-Mond 0.914 0.914 0.909  0.395
  K562       nMMD         SCP 0.910 0.813 0.979  0.510
  K562       nMMD   NCP-model 0.910 0.811 0.982  0.448
  K562       nMMD  Mond-prior 0.915 0.825 0.971  0.400
  K562       nMMD  Rob2-prior 0.961 0.904 0.994  0.400
  K562       nMMD Oracle-Mond 0.913 0.917 0.909  0.423
  K562        nW1         SCP 0.909 0.816 0.983  0.493
  K562        nW1   NCP-model 0.906 0.829 0.974  0.477
  K562        nW1  Mond-prior 0.914 0.856 0.949  0.465
  K562        nW1  Rob2-prior 0.957 0.921 0.981  0.465
  K562        nW1 Oracle-Mond 0.917 0.917 0.910  0.470
  RPE1 raw_Energy         SCP 0.909 0.972 0.808  1.077
  RPE1 raw_Energy   NCP-model 0.905 0.972 0.823  0.997
  RPE1 raw_Energy  Mond-prior 0.906 0.922 0.874  0.866
  RPE1 raw_Energy  Rob2-prior 0.953 0.962 0.934  0.866
  RPE1 raw_Energy Oracle-Mond 0.909 0.903 0.911  0.892
  RPE1    nEnergy         SCP 0.904 0.759 0.987  0.661
  RPE1    nEnergy   NCP-model 0.902 0.757 0.989  0.604
  RPE1    nEnergy  Mond-prior 0.903 0.775 0.988  0.325
  RPE1    nEnergy  Rob2-prior 0.946 0.866 0.998  0.326
  RPE1    nEnergy Oracle-Mond 0.907 0.904 0.910  0.428
  RPE1       nMMD         SCP 0.902 0.755 0.988  0.653
  RPE1       nMMD   NCP-model 0.903 0.762 0.989  0.594
  RPE1       nMMD  Mond-prior 0.904 0.772 0.989  0.361
  RPE1       nMMD  Rob2-prior 0.947 0.865 0.998  0.362
  RPE1       nMMD Oracle-Mond 0.907 0.900 0.913  0.438
  RPE1        nW1         SCP 0.901 0.770 0.986  0.500
  RPE1        nW1   NCP-model 0.903 0.775 0.985  0.474
  RPE1        nW1  Mond-prior 0.904 0.794 0.988  0.419
  RPE1        nW1  Rob2-prior 0.948 0.879 0.998  0.420
  RPE1        nW1 Oracle-Mond 0.908 0.905 0.912  0.439
```
