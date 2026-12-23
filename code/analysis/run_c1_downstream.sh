#!/bin/zsh
# run_c1_downstream.sh —— C1 下游检验：HEK293T 用被抬高的信度（只做批次匹配，@ntc0）与诚实信度（NTC 回归，主分析）分别跑 C3
# 主分析的对应输出已在 results/c3/bounds_hek293t_linear.txt、select_rel_hek293t_linear.txt
set -e
cd "${0:A:h}/../.."
PY=(.venv/bin/python -I -B)
$PY code/analysis/c3_bounds.py linear 30 hek293t@ntc0 random,half_depth,tilt_rho > results/c1/bounds_hek293t_ntc0.txt
echo "$(date +%T) bounds 完成"
$PY code/analysis/c3_select.py linear 30 random,half_depth,tilt_rho hek293t@ntc0 rel > results/c1/select_rel_hek293t_ntc0.txt
echo "$(date +%T) select 完成"
