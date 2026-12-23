#!/bin/zsh
# run_items_7_9.sh
#   第 7 项：MSE 误差下加入 Mondrian-eff（按测量前预测的效应大小三档校准），4 个 Weissman 筛选，random，30 次
#   第 9 项：主分析（e = 1 − r）random 划分重跑并保存每次划分的结果，用于按划分的变异区间（6 个筛选）
set -e
cd "${0:A:h}/../.."
PY=(.venv/bin/python -I -B)
while pgrep -f "run_c1_rhoraw.sh" > /dev/null; do sleep 60; done  # 等 C1 隔离版跑完，避免抢 CPU
for ds in k562 rpe1 hepg2 jurkat; do
  $PY code/analysis/c3_bounds.py linear 30 $ds random mse > results/c3/error_metric/bounds_${ds}_mse_meff.txt
  echo "$(date +%T) 第 7 项 $ds 完成"
done
for ds in k562 rpe1 hepg2 jurkat hct116 hek293t; do
  rm -f results/c3/reps/${ds}_random.csv
  $PY code/analysis/c3_bounds.py linear 30 $ds random r results/c3/reps/${ds}_random.csv > results/c3/reps/bounds_${ds}_random.txt
  echo "$(date +%T) 第 9 项 $ds 完成"
done
