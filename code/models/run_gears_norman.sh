#!/bin/bash
# run_gears_norman.sh —— 本机（MPS）跑 GEARS Norman 5 折 × 2 种划分（种子 0，10 个 epoch）
# 用法（在 route1/ 下）：nohup caffeinate -is bash code/models/run_gears_norman.sh > results/norman/gears_run.log 2>&1 &
# 断点续跑：重跑同一命令，已完成的折自动跳过
set -u
cd "$(dirname "$0")/../.."
export PYTORCH_ENABLE_MPS_FALLBACK=1 GEARS_DEVICE=${GEARS_DEVICE:-mps} GEARS_ROOT="$PWD/data/norman2019/gears"  # 含 norman_sub 与共享 GO 文件的符号链接
EPOCHS=${EPOCHS:-10}
echo "开始：$(date '+%F %T') | epoch ${EPOCHS}"
for d in random gene; do
  for f in 0 1 2 3 4; do
    echo "=== ${d} 第 ${f} 折开始：$(date '+%F %T')"
    .venv-gears/bin/python -B code/models/gears_norman_cv.py train --design "$d" --fold "$f" --seed 0 --epochs "$EPOCHS" 2>&1 \
      | grep --line-buffered -v -E "Step [0-9]+ Train|Warning|warnings.warn|from pandas.core"
    echo "=== ${d} 第 ${f} 折结束：$(date '+%F %T')，退出码 ${PIPESTATUS[0]}"
  done
done
echo "全部完成：$(date '+%F %T')"
