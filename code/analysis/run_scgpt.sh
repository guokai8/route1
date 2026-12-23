#!/bin/bash
# run_scgpt.sh —— scGPT（studio 上的 5 折输出）接入 C2 / C3 分析，与 GEARS 同一流程
# 前提：data/scgpt_k562/fold{0..4}_seed0.npz（从 studio ~/route1_scgpt/out/ 拷回）
# 用法（在 route1/ 下）：bash code/analysis/run_scgpt.sh
set -euo pipefail
cd "$(dirname "$0")/../.."
D=data/scgpt_k562
ls $D/fold{0,1,2,3,4}_seed0.npz > /dev/null
# 观测量与划分与 GEARS 相同（同一 GEARS 预处理数据、同一 folds.json）
cp -n data/gears_k562_local/obs_bundle.npz data/gears_k562_local/folds.json $D/
cmp data/gears_k562_local/folds.json $D/folds.json
mkdir -p results/scgpt_k562
.venv/bin/python -I -B code/analysis/gears_c2.py $D results/scgpt_k562 | tee results/scgpt_k562/summary.txt
.venv/bin/python -I -B code/analysis/c3_gears.py 20 results/scgpt_k562 | tee results/c3/scgpt_k562.txt
echo "完成：results/scgpt_k562/summary.txt（C2；表中\"gears\"列即 scGPT），results/c3/scgpt_k562.txt（C3）"
