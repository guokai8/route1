#!/bin/zsh
# run_c3_v2.sh —— 审稿修改（第一轮）后重跑主 C3：c3_bounds / c3_select 加入严格前瞻（nocell）版本、
# 不截断权重的 WCP、蒙特卡洛标准误；逐次划分写 CSV。与原运行相同的种子与划分（原 *-xline 结果可逐行复现）。
# 运行：zsh code/analysis/run_c3_v2.sh "k562 rpe1 hepg2" > results/c3/v2/run_<名>.log 2>&1
# v3（主方法 Mond-prior：按先验可得性分层校准）：C3OUT=results/c3/v3 PYBIN=… zsh code/analysis/run_c3_v2.sh "…"
set -e
cd "${0:A:h}/../.."
PY=(${PYBIN:-.venv/bin/python} -I -B)
A=code/analysis
R=${C3OUT:-results/c3/v2}
mkdir -p $R/reps
KINDS=random,half_depth,tilt_rho,tilt_study,family
TILTS=tilt_rho:0.3,tilt_rho:0.6,tilt_rho:0.9
for l in ${=1}; do
  $PY $A/c3_bounds.py linear 30 $l $KINDS r $R/reps/bounds_${l}.csv > $R/bounds_${l}_linear.txt
  echo "$(date +%T) bounds $l 完成"
  $PY $A/c3_select.py linear 30 $KINDS $l rel > $R/select_rel_${l}_linear.txt
  echo "$(date +%T) select_rel $l 完成"
  $PY $A/c3_bounds.py linear 20 $l $TILTS > $R/tiltcurve_bounds_${l}.txt
  $PY $A/c3_select.py linear 20 $TILTS $l rel > $R/tiltcurve_select_rel_${l}.txt
  echo "$(date +%T) tiltcurve $l 完成"
done
echo V2_DONE
