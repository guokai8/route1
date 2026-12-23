"""
gears_norman_cv.py —— GEARS 在 Norman 2019（单基因 + 组合 CRISPRa）上的 5 折交叉拟合（random / gene 两种划分，见 norman_folds.py）。

复用 gears_k562_cv.py 的兼容性修补（cell-gears 0.1.2 与新版 pandas / scipy / torch_geometric）与训练设定（hidden 64，
uncertainty 模式，batch 32，每折不同 seed 防止共表达网络缓存泄漏）。
阶段
  prep   GEARS 预处理版 Norman 下采样：每个条件最多 MAX_CELLS 个细胞、对照最多 MAX_CTRL 个 → data/norman2019/gears/norman_sub/
  train  --design random|gene --fold f --seed s --epochs E：训练，预测该折测试扰动（单基因 [A]，组合 [A, B]），
         写 data/norman2019/gears/<design>/fold{f}_seed{s}.npz（conds = scPerturb 写法，pred[n, 基因]，unc，基因名）
运行：.venv-gears/bin/python -B code/models/gears_norman_cv.py prep
      bash code/models/run_gears_norman.sh
"""
import argparse
import json
import os
import pathlib
import pickle
import random
import sys
import time

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import gears_k562_cv as gk  # noqa: E402

REPO = pathlib.Path(__file__).resolve().parents[2]
RAW = REPO / "data" / "norman2019" / "raw" / "norman"
BASE = REPO / "data" / "norman2019" / "gears"
SUB = BASE / "norman_sub"
FOLDS = REPO / "data" / "norman2019" / "folds.json"
MAX_CELLS, MAX_CTRL, SEED = 100, 3000, 20261202
ALIAS = {"RHOXF2BB": "RHOXF2"}  # GEARS → scPerturb


def stage_prep():
    import scanpy as sc
    ad = sc.read_h5ad(RAW / "perturb_processed.h5ad")
    cond = ad.obs["condition"].astype(str).to_numpy()
    rng = np.random.default_rng(SEED)
    keep = []
    for c in np.unique(cond):
        idx = np.where(cond == c)[0]
        keep.append(rng.choice(idx, min(MAX_CTRL if c == "ctrl" else MAX_CELLS, len(idx)), replace=False))
    keep = np.sort(np.concatenate(keep))
    SUB.mkdir(parents=True, exist_ok=True)
    ad[keep].copy().write_h5ad(SUB / "perturb_processed.h5ad")
    print(f"下采样：{len(keep)} / {ad.n_obs} 个细胞（每条件 ≤ {MAX_CELLS}，对照 ≤ {MAX_CTRL}）→ {SUB}")


def build(design, fold, seed, out):
    gk.patch_gears()
    gk.patch_pyg()
    import torch
    from gears import GEARS, PertData
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    pd_ = PertData(os.environ.get("GEARS_ROOT", str(BASE)))  # BASE 含 norman_sub 与 GO 文件的符号链接（共表达网络缓存写在 BASE/norman_sub）
    pd_.load(data_path=str(SUB))
    avail = set(pd_.adata.obs["condition"].astype(str).unique())
    f = json.loads(FOLDS.read_text())[design][str(fold)]
    sp_ = {"train": [c for c in f["train_g"] if c in avail], "val": [c for c in f["val_g"] if c in avail],
           "test": [c for c in f["test_g"] if c in avail]}
    spath = out / f"split_fold{fold}.pkl"
    with open(spath, "wb") as fh:
        pickle.dump(sp_, fh)
    # 每个设计、每折、每个种子不同的 seed（共表达网络按 (split, seed, train_gene_set_size) 缓存）
    pd_.prepare_split(split="custom", seed=10000 * (design == "gene") + 1000 * seed + fold, split_dict_path=str(spath))
    pd_.train_gene_set_size = 0.75
    pd_.get_dataloader(batch_size=32, test_batch_size=128)
    pd_.dataloader.pop("test_loader", None)
    dev = os.environ.get("GEARS_DEVICE") or ("cuda" if torch.cuda.is_available()
                                             else "mps" if torch.backends.mps.is_available() else "cpu")
    print("设备：", dev, "| 训练 / 验证 / 测试条件", len(sp_["train"]), len(sp_["val"]), len(sp_["test"]))
    model = GEARS(pd_, device=dev)
    model.model_initialize(hidden_size=64, uncertainty=True)
    return model, f


def stage_train(design, fold, seed, epochs):
    out = BASE / design
    out.mkdir(parents=True, exist_ok=True)
    fp = out / f"fold{fold}_seed{seed}.npz"
    if fp.exists():
        print("已存在，跳过：", fp)
        return
    t = time.time()
    model, f = build(design, fold, seed, out)
    model.train(epochs=epochs)
    # GEARS 只能预测扰动图（GO）中的基因：IER5L、KIAA1804、RHOXF2BB 不在图中，涉及它们的 6 个扰动跳过（分析时记为缺失）
    queries, names = [], []
    for p in f["test"]:
        gs = [{v: k for k, v in ALIAS.items()}.get(g, g) for g in p.split("_")]
        if all(g in model.pert_list for g in gs):
            queries.append(gs)
            names.append(p)
    print(f"可预测 {len(names)} / {len(f['test'])} 个测试扰动")
    pred, unc = model.predict(queries)
    keys = ["_".join(q) for q in queries]
    P = np.array([pred[k] for k in keys], np.float32)
    U = np.array([unc[k] for k in keys], np.float32)
    genes = np.asarray(model.adata.var["gene_name"].astype(str), dtype=str)
    np.savez(fp, conds=np.array(names, dtype=str), pred=P, unc=U, genes=genes, fold=fold, seed=seed, epochs=epochs,
             design=design, seconds=time.time() - t)
    print(f"{design} 第 {fold} 折 / 种子 {seed}：{len(names)} 个测试扰动，用时 {(time.time() - t) / 60:.1f} 分钟 → {fp}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["prep", "train"])
    ap.add_argument("--design", choices=["random", "gene"], default="random")
    ap.add_argument("--fold", type=int, default=0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--epochs", type=int, default=10)
    a = ap.parse_args()
    stage_prep() if a.stage == "prep" else stage_train(a.design, a.fold, a.seed, a.epochs)
