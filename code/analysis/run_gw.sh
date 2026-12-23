#!/bin/bash
# run_gw.sh —— X-Atlas 全基因组靶点集合的 C2 / C3（审稿意见 R2-M3）；在 Colab 上与聚合文件同处运行，避免下载 3 GB
# 用法（在 route1/ 下）：bash code/analysis/run_gw.sh hek293t [重复次数，默认 30]
set -e
L=$1
REPS=${2:-30}
PY="python -I -B"
A=code/analysis
mkdir -p results/c3/gw results/phase3_xatlas_${L}_gw
echo "$(date +%T) $L：phase3（C2）开始"
$PY $A/k562_phase3_minimal.py data/xatlas_agg_gw/xatlas_${L}_agg.npz results/phase3_xatlas_${L}_gw 1 > results/phase3_xatlas_${L}_gw/summary.txt
echo "$(date +%T) $L：bounds 开始"
$PY $A/c3_bounds.py linear $REPS ${L}_gw random > results/c3/gw/bounds_${L}_gw.txt
echo "$(date +%T) $L：select 开始"
$PY $A/c3_select.py linear $REPS random ${L}_gw rel > results/c3/gw/select_rel_${L}_gw.txt
echo "$(date +%T) $L：revision 开始"
$PY $A/c3_revision.py ${L}_gw $REPS random > results/c3/gw/revision_${L}_gw.log 2>&1
cp results/c3/revision/${L}_gw.txt results/c3/gw/
echo "$(date +%T) $L：全部完成"
