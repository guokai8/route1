"""
gears_k562_cv.py —— 在 Colab GPU 上做 GEARS 的 5 折交叉拟合（K562 essential，GEARS 官方预处理数据），
为 C2 分析提供深度模型的逐扰动预测与不确定性。

阶段（每个阶段单独调用，便于断点续跑）
  prep   下载 GEARS 的 replogle_k562_essential（dataverse 7458695），用**全部细胞**计算观测量
         （每个条件的均值、随机对半均值、对照均值与对半），写 obs_bundle.npz；
         再按条件下采样细胞（训练加速），写到新的数据目录；生成 5 折划分 folds.json
  time   用第 0 折训练 1 个 epoch，打印耗时，用来估计总时长
  train  --fold f --seed s --epochs E：训练（uncertainty 模式），对该折测试扰动预测，写 fold{f}_seed{s}.npz

两处 GEARS 自定义划分的坑（已核对 cell-gears 0.1.2 源码）
  1. prepare_split(split='custom') 不设置 train_gene_set_size，GEARS 初始化会报 AttributeError → 手动补上
  2. 共表达网络按 (split, seed, train_gene_set_size) 缓存；各折若用同一个 seed 会复用第一折的网络，
     而那个网络用到了后面各折的测试扰动（信息泄漏）→ 每折、每个种子用不同的 seed 编号
另外：cell-gears 依赖已移除的 torch_geometric.data.DataLoader → 导入前打补丁；
      新版 pandas / scipy 与 cell-gears 0.1.2 的两处不兼容 → 导入前修补源码（GEARS_PATCHES）
下采样（偏离 GEARS 默认设置，写入局限）：每个扰动最多 MAX_CELLS 个细胞，对照最多 MAX_CTRL 个
"""
import argparse
import json
import os
import pathlib
import pickle
import random
import subprocess
import time

import numpy as np

DATA_URL = "https://dataverse.harvard.edu/api/access/datafile/7458695"
ROOT = pathlib.Path(os.environ.get("GEARS_ROOT", "/content/gears_data"))  # 本机运行时用环境变量改路径
FULL = ROOT / "replogle_k562_essential"
N_FOLD, VAL_FRAC, SPLIT_SEED = 5, 0.1, 20261123
# 审稿意见 R2-M9 / R3-M3：GEARS_MAX_CELLS=0 时不下采样（全部细胞，GEARS 默认设置），写到 k562ess_full
MAX_CELLS, MAX_CTRL = int(os.environ.get("GEARS_MAX_CELLS", 50)), int(os.environ.get("GEARS_MAX_CTRL", 3000))
SUB = ROOT / ("k562ess_sub" if MAX_CELLS else "k562ess_full")


# cell-gears 0.1.2 与新版依赖的不兼容处（2026-11-23 在 Colab 上遇到，并扫描了全部源码确认只有这些）
GEARS_PATCHES = [
    # 新版 pandas：Series[0] 按位置取值已移除 → KeyError: 0
    ("pertdata.py", "adata_.obs['condition_name'][0]", "adata_.obs['condition_name'].iloc[0]"),
    # 新版 scipy：稀疏矩阵不接受 pandas 布尔 Series 作索引 → AttributeError: 'Series' object has no attribute 'nonzero'
    ("gears.py", "self.adata.X[self.adata.obs.condition == 'ctrl']",
     "self.adata.X[(self.adata.obs.condition == 'ctrl').to_numpy()]"),
    # 新版 pandas：groupby().apply() 不再把分组列传给函数，结果丢失 target 列 → KeyError: 'target'
    # 改为等价写法：按 importance 稳定降序排序后每组取前 k+1 行（与 nlargest(keep='first') 选出的行相同）
    ("utils.py",
     "df_out = df_jaccard.groupby('target').apply(lambda x: x.nlargest(k + 1,\n"
     "                                    ['importance'])).reset_index(drop = True)",
     "df_out = df_jaccard.sort_values('importance', ascending=False, kind='stable')"
     ".groupby('target').head(k + 1).reset_index(drop = True)"),
]


def patch_gears():
    """导入 GEARS 之前修改已安装的源码（幂等：已修补则跳过）。"""
    import importlib.util
    pkg = pathlib.Path(importlib.util.find_spec("gears").origin).parent
    for fname, old, new in GEARS_PATCHES:
        f = pkg / fname
        s = f.read_text()
        if old in s:
            f.write_text(s.replace(old, new))
            print("已修补", f.name, "→", new)


def patch_pyg():
    import torch_geometric.data as pygd
    from torch_geometric.loader import DataLoader
    pygd.DataLoader = DataLoader


def stage_prep(out: pathlib.Path):
    import scanpy as sc
    import scipy.sparse as sp
    ROOT.mkdir(parents=True, exist_ok=True)
    if not (FULL / "perturb_processed.h5ad").exists():
        z = ROOT / "k562.zip"
        subprocess.run(["curl", "-L", "--retry", "5", "-o", str(z), DATA_URL], check=True)
        subprocess.run(["unzip", "-q", "-o", str(z), "-d", str(ROOT)], check=True)
    ad = sc.read_h5ad(FULL / "perturb_processed.h5ad")
    print("完整数据：", ad.shape, "| obs 列：", list(ad.obs.columns), "| X 类型：", type(ad.X).__name__)
    X = ad.X.tocsr() if sp.issparse(ad.X) else sp.csr_matrix(ad.X)
    cond = np.asarray(ad.obs["condition"].astype(str), dtype=str)
    genes = np.asarray(ad.var["gene_name"].astype(str), dtype=str)  # 存成普通字符串数组，读取时不需要 pickle
    rng = np.random.default_rng(SPLIT_SEED)
    rbit = rng.integers(0, 2, X.shape[0])
    conds = np.array(sorted(set(cond) - {"ctrl"}))
    ci = {c: i for i, c in enumerate(conds)}

    def group_mean(mask_rows, codes, n_groups):
        idx = np.where(mask_rows)[0]
        A = sp.csr_matrix((np.ones(len(idx)), (codes[idx], idx)), shape=(n_groups, X.shape[0]))
        n = np.asarray(A.sum(1)).ravel()
        return np.asarray((A @ X).todense()) / np.maximum(n, 1)[:, None], n

    code = np.array([ci.get(c, -1) for c in cond])
    isp = code >= 0
    mean, n = group_mean(isp, np.where(isp, code, 0), len(conds))
    h0, n0 = group_mean(isp & (rbit == 0), np.where(isp, code, 0), len(conds))
    h1, n1 = group_mean(isp & (rbit == 1), np.where(isp, code, 0), len(conds))
    isc = cond == "ctrl"
    zero = np.zeros(X.shape[0], int)
    c_all, nc = group_mean(isc, zero, 1)
    c0, _ = group_mean(isc & (rbit == 0), zero, 1)
    c1, _ = group_mean(isc & (rbit == 1), zero, 1)
    pert_gene = np.array([c.replace("+ctrl", "").replace("ctrl+", "") for c in conds])
    out.mkdir(parents=True, exist_ok=True)
    np.savez(out / "obs_bundle.npz", genes=genes, conds=conds, pert_gene=pert_gene, n_cells=n, n0=n0, n1=n1,
             mean=mean.astype(np.float32), h0=h0.astype(np.float32), h1=h1.astype(np.float32),
             ctrl=c_all[0].astype(np.float32), ctrl0=c0[0].astype(np.float32), ctrl1=c1[0].astype(np.float32),
             n_ctrl=nc[0])
    print(f"观测量：{len(conds)} 个扰动条件，{len(genes)} 个基因，对照 {int(nc[0])} 个细胞；每条件细胞中位 {np.median(n):.0f}")
    # 下采样写新目录（uns 中的 DE 基因、非零基因等信息随 AnnData 保留）
    keep = []
    for c in np.unique(cond):
        idx = np.where(cond == c)[0]
        m = MAX_CTRL if c == "ctrl" else MAX_CELLS
        keep.append(idx if m <= 0 else rng.choice(idx, min(m, len(idx)), replace=False))
    keep = np.sort(np.concatenate(keep))
    SUB.mkdir(parents=True, exist_ok=True)
    ad[keep].copy().write_h5ad(SUB / "perturb_processed.h5ad")
    print(f"下采样：{len(keep)} 个细胞（每扰动 ≤{MAX_CELLS}，对照 ≤{MAX_CTRL}）")
    # 5 折划分（只在 GEARS GO 图能覆盖的扰动上做；GO 过滤在 PertData.load 里完成，这里先全部分折，训练时再取交集）
    perm = rng.permutation(len(conds))
    folds = {}
    for f in range(N_FOLD):
        test = conds[perm[np.arange(len(conds)) % N_FOLD == f]]
        rest = np.setdiff1d(conds, test)
        val = rng.choice(rest, int(round(VAL_FRAC * len(rest))), replace=False)
        folds[f] = dict(test=sorted(test.tolist()), val=sorted(val.tolist()),
                        train=sorted(np.setdiff1d(rest, val).tolist()) + ["ctrl"])
    (out / "folds.json").write_text(json.dumps(folds))
    print("5 折划分已写入：", {f: len(v["test"]) for f, v in folds.items()})


def build(fold: int, seed: int, out: pathlib.Path):
    patch_gears()
    patch_pyg()
    import torch
    from gears import PertData, GEARS
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    pd_ = PertData(str(ROOT))
    pd_.load(data_path=str(SUB))
    avail = set(pd_.adata.obs["condition"].astype(str).unique())
    sp_ = json.loads((out / "folds.json").read_text())[str(fold)]
    sp_ = {k: [c for c in v if c in avail] for k, v in sp_.items()}
    spath = out / f"split_fold{fold}.pkl"
    with open(spath, "wb") as fh:
        pickle.dump(sp_, fh)
    pd_.prepare_split(split="custom", seed=1000 * seed + fold, split_dict_path=str(spath))  # 坑 2：每折不同 seed
    pd_.train_gene_set_size = 0.75  # 坑 1：custom 划分不设置这个属性
    pd_.get_dataloader(batch_size=32, test_batch_size=128)
    # 去掉 GEARS 内部的测试评估：train() 结束时会对测试集做 deeper_analysis / non_dropout_analysis，
    # 其中把整个表达矩阵转成稠密矩阵，叠加仍在内存中的训练集评估结果，在 Colab 免费版（约 12.7 GB）上被系统杀掉
    # （2026-11-23：只打印到 "Best performing model"，没有报错、没有写出 timing.json）。
    # 我们的评估由 gears_c2.py 独立完成，测试扰动的预测用 model.predict()，不依赖 test_loader。
    pd_.dataloader.pop("test_loader", None)
    # 设备：GEARS_DEVICE 环境变量优先；否则 cuda > mps（Apple 芯片）> cpu
    dev = os.environ.get("GEARS_DEVICE") or ("cuda" if torch.cuda.is_available()
                                             else "mps" if torch.backends.mps.is_available() else "cpu")
    print("设备：", dev)
    model = GEARS(pd_, device=dev)
    model.model_initialize(hidden_size=64, uncertainty=True)
    return model, sp_


def stage_time(out):
    model, sp_ = build(0, 0, out)
    t = time.time()
    model.train(epochs=1)
    sec = time.time() - t
    print(f"\n第 0 折 1 个 epoch（含 GEARS 每轮的训练集 / 验证集评估）：{sec / 60:.1f} 分钟；"
          f"训练条件 {len(sp_['train'])} 个")
    print(f"估计：每折 E 个 epoch 约 {sec / 60:.1f} × E 分钟；5 折 × 10 个 epoch ≈ {sec * 50 / 3600:.1f} 小时（上界）")
    (out / "timing.json").write_text(json.dumps(dict(sec_per_epoch=sec, n_train=len(sp_["train"]))))


def stage_train(out, fold, seed, epochs):
    f = out / f"fold{fold}_seed{seed}.npz"
    if f.exists():
        print("已存在，跳过：", f)
        return
    t = time.time()
    model, sp_ = build(fold, seed, out)
    model.train(epochs=epochs)
    test = [c for c in sp_["test"] if c != "ctrl"]
    genes = [c.replace("+ctrl", "").replace("ctrl+", "") for c in test]
    pred, unc = model.predict([[g] for g in genes])
    P = np.array([pred[g] for g in genes], np.float32)
    U = np.array([unc[g] for g in genes], np.float32)
    np.savez(f, conds=np.array(test), pred=P, unc=U, fold=fold, seed=seed, epochs=epochs,
             n_train=len(sp_["train"]), n_val=len(sp_["val"]), seconds=time.time() - t)
    print(f"第 {fold} 折 / 种子 {seed}：{len(test)} 个测试扰动，用时 {(time.time() - t) / 60:.1f} 分钟 → {f}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["prep", "time", "train"])
    ap.add_argument("--out", default="/content/drive/MyDrive/gears_k562")
    ap.add_argument("--fold", type=int, default=0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--epochs", type=int, default=10)
    a = ap.parse_args()
    out = pathlib.Path(a.out)
    {"prep": lambda: stage_prep(out), "time": lambda: stage_time(out),
     "train": lambda: stage_train(out, a.fold, a.seed, a.epochs)}[a.stage]()
