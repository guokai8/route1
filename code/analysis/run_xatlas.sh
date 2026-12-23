#!/bin/zsh
# run_xatlas.sh —— X-Atlas/Orion（v2，批次匹配）跨实验室验证全流程，约 5–6 小时（C3 脚本内部已多进程）
# 1 伪靶基因检验  2 C2（phase3）  3 C3 误差上界 / 保形选择（相对阈值）/ 倾斜强度曲线
# 4 先验来源对照（随机划分）：反向迁移（Weissman 目标 ← X-Atlas 先验）与实验室内迁移（X-Atlas 另一细胞系）
# 运行：zsh code/analysis/run_xatlas.sh > results/c3/run_xatlas.log 2>&1
set -e
cd "${0:A:h}/../.."
PY=(.venv/bin/python -I -B)
A=code/analysis
R=results/c3
KINDS=random,half_depth,tilt_rho,tilt_study,family
TILTS=tilt_rho:0.3,tilt_rho:0.6,tilt_rho:0.9

for l in hct116 hek293t; do
  $PY $A/null_test_agg.py data/xatlas_agg_v2/xatlas_${l}_agg.npz 1 | tee $R/null_xatlas_${l}.txt
  mkdir -p results/phase3_xatlas_$l
  $PY $A/k562_phase3_minimal.py data/xatlas_agg_v2/xatlas_${l}_agg.npz results/phase3_xatlas_$l 1 > results/phase3_xatlas_$l/summary.txt
  echo "$(date +%T) phase3 $l 完成"
done

for l in hct116 hek293t; do
  $PY $A/c3_bounds.py linear 30 $l $KINDS > $R/bounds_${l}_linear.txt
  echo "$(date +%T) bounds $l 完成"
  $PY $A/c3_select.py linear 30 $KINDS $l rel > $R/select_rel_${l}_linear.txt
  echo "$(date +%T) select_rel $l 完成"
  $PY $A/c3_bounds.py linear 20 $l $TILTS > $R/tiltcurve_bounds_${l}.txt
  $PY $A/c3_select.py linear 20 $TILTS $l rel > $R/tiltcurve_select_rel_${l}.txt
  echo "$(date +%T) tiltcurve $l 完成"
done

# 先验来源对照（随机划分，30 次）
for spec in k562:hct116+hek293t rpe1:hct116+hek293t hepg2:hct116+hek293t jurkat:hct116+hek293t hct116:hek293t hek293t:hct116; do
  name=${spec/:/_from_}
  $PY $A/c3_bounds.py linear 30 $spec random > $R/xsrc_bounds_${name//+/_}.txt
  echo "$(date +%T) xsrc $spec 完成"
done
