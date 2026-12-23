#!/bin/zsh
# run_c1_rhoraw.sh —— C1 下游检验（隔离版）：HEK293T 的预测、误差与先验特征都不变，只把实测信度换成未校正（被抬高）的版本
set -e
cd "${0:A:h}/../.."
PY=(.venv/bin/python -I -B)
$PY code/analysis/c3_bounds.py linear 30 hek293t@rhoraw random,tilt_rho > results/c1/bounds_hek293t_rhoraw.txt
echo "$(date +%T) bounds 完成"
$PY code/analysis/c3_select.py linear 30 random,tilt_rho hek293t@rhoraw rel > results/c1/select_rel_hek293t_rhoraw.txt
echo "$(date +%T) select 完成"
