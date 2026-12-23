#!/bin/bash
# run_gears_local.sh —— 本机（Apple 芯片 MPS）跑 GEARS 5 折交叉拟合（种子 0，10 个 epoch）
# 用法（在 route1/ 下）：nohup caffeinate -is bash code/models/run_gears_local.sh > results/gears_k562/local_run.log 2>&1 &
# 断点续跑：重新执行同一命令即可，已完成的折（data/gears_k562_local/fold{f}_seed0.npz）会自动跳过
set -u
cd "$(dirname "$0")/../.."
export PYTORCH_ENABLE_MPS_FALLBACK=1 GEARS_DEVICE=mps GEARS_ROOT="$PWD/data/gears_local"
OUT="$PWD/data/gears_k562_local"
SEED=${SEED:-0}
EPOCHS=${EPOCHS:-10}
echo "开始：$(date '+%F %T') | 种子 $SEED | epoch $EPOCHS | 输出 $OUT"
for f in 0 1 2 3 4; do
  echo "=== 第 $f 折开始：$(date '+%F %T')"
  .venv-gears/bin/python -B code/models/gears_k562_cv.py train --fold "$f" --seed "$SEED" --epochs "$EPOCHS" --out "$OUT" 2>&1 \
    | grep -v -E "Step [0-9]+ Train|Warning|warnings.warn|from pandas.core"
  echo "=== 第 $f 折结束：$(date '+%F %T')，退出码 ${PIPESTATUS[0]}"
done
echo "全部完成：$(date '+%F %T')"
ls -la "$OUT"
