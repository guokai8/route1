#!/bin/bash
# run_scgpt_studio.sh —— 在 Mac Studio（M4 Max，MPS）上跑 scGPT 5 折交叉拟合（种子 0）
# 目录：~/route1_scgpt/{scgpt_k562_cv.py, folds.json, data/perturb_processed.h5ad, ckpt/, wheel/scgpt/, out/}
# 用法（在 studio 上）：cd ~/route1_scgpt && nohup caffeinate -is bash run_scgpt_studio.sh > run.log 2>&1 &
# 断点续跑：重新执行同一命令即可，已完成的折（out/fold{f}_seed0.npz）自动跳过，未完成的折从最近的 epoch 继续
# 精简设定（2026-11-30，用户选定）：10 个 epoch + 早停（验证损失 3 个 epoch 未下降），预测 100 个对照细胞，MC dropout 8 次 × 20 个
# 计时（M4 Max，MPS，微批次 16）：4.9 秒/批次，600 批次/epoch ≈ 50 分钟/epoch
set -u
cd "$(dirname "$0")"
EPOCHS=${EPOCHS:-10}
MICRO=${MICRO:-16}
PATIENCE=${PATIENCE:-3}
POOL=${POOL:-100}
MC_POOL=${MC_POOL:-20}
echo "开始：$(date '+%F %T') | epoch ${EPOCHS}（早停 ${PATIENCE}）| 微批次 ${MICRO} | 对照细胞 ${POOL} / MC ${MC_POOL}"
for f in 0 1 2 3 4; do
  echo "=== 第 ${f} 折开始：$(date '+%F %T')"
  .venv/bin/python -B scgpt_k562_cv.py train --fold "$f" --seed 0 --epochs "$EPOCHS" --micro "$MICRO" --patience "$PATIENCE" --pool "$POOL" --mc-pool "$MC_POOL" \
    --data data --folds folds.json --ckpt ckpt --wheel wheel --out out 2>&1 | grep --line-buffered -v -E "Warning|warnings.warn|GradScaler"
  echo "=== 第 ${f} 折结束：$(date '+%F %T')，退出码 ${PIPESTATUS[0]}"
done
echo "全部完成：$(date '+%F %T')"
ls -la out
