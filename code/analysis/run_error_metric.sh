#!/bin/zsh
# run_error_metric.sh —— 误差定义敏感性分析：e = 1 − r_c 与 MSE（默认分析为 1 − r），4 个 Weissman 筛选，random + tilt_rho（λ = 1.2），各 30 次
# 运行：zsh code/analysis/run_error_metric.sh > results/c3/error_metric/run.log 2>&1
set -e
cd "${0:A:h}/../.."
for m in rc mse; do
  for ds in k562 rpe1 hepg2 jurkat; do
    .venv/bin/python -I -B code/analysis/c3_bounds.py linear 30 $ds random,tilt_rho $m > results/c3/error_metric/bounds_${ds}_${m}.txt
    echo "$(date +%T) $m $ds 完成"
  done
done
