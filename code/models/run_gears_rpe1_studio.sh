#!/bin/bash
# run_gears_rpe1_studio.sh -- Train 5-fold GEARS on RPE1 essential (M4 Max MPS, matching K562 settings)
set -u
cd "$HOME/route1"
export PYTORCH_ENABLE_MPS_FALLBACK=1
export GEARS_DEVICE=mps
export GEARS_ROOT="$PWD/data/gears_rpe1"
OUT="$PWD/data/gears_rpe1_local"
mkdir -p "$OUT"
# Reuse gears_k562_cv.py by pointing FULL/SUB to replogle_rpe1_essential
echo "START RPE1 GEARS: $(date '+%F %T')"
for f in 0 1 2 3 4; do
  if [ -f "$OUT/fold${f}_seed0.npz" ]; then
    echo "Fold $f already exists, skipping."
    continue
  fi
  echo "=== Fold $f start: $(date '+%F %T')"
  .venv-gears/bin/python -B -c "
import pathlib, sys
sys.path.insert(0, 'code/models')
import gears_k562_cv as gk
gk.ROOT = pathlib.Path('$PWD/data/gears_rpe1')
gk.FULL = gk.ROOT / 'raw' / 'replogle_rpe1_essential'
gk.SUB = gk.ROOT / 'rpe1ess_sub'
# Prep subsampled h5ad only if missing
if not (gk.SUB / 'perturb_processed.h5ad').exists():
    import scanpy as sc, scipy.sparse as sp, numpy as np
    ad = sc.read_h5ad(gk.FULL / 'perturb_processed.h5ad')
    cond = np.asarray(ad.obs['condition'].astype(str), dtype=str)
    rng = np.random.default_rng(gk.SPLIT_SEED)
    keep = []
    for c in np.unique(cond):
        idx = np.where(cond == c)[0]
        m = gk.MAX_CTRL if c == 'ctrl' else gk.MAX_CELLS
        keep.append(idx if m <= 0 else rng.choice(idx, min(m, len(idx)), replace=False))
    keep = np.sort(np.concatenate(keep))
    gk.SUB.mkdir(parents=True, exist_ok=True)
    ad[keep].copy().write_h5ad(gk.SUB / 'perturb_processed.h5ad')
    print(f'Subsampled RPE1: {len(keep)} cells')
gk.stage_train(pathlib.Path('$OUT'), $f, 0, 10)
" 2>&1 | grep -v -E "Step [0-9]+ Train|Warning|warnings.warn|from pandas.core"
  echo "=== Fold $f end: $(date '+%F %T') exit=${PIPESTATUS[0]}"
done
echo "RPE1_GEARS_ALL_DONE: $(date '+%F %T')"
