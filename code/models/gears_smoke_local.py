"""
gears_smoke_local.py —— 本机（Apple 芯片 MPS / CPU）GEARS 冒烟测试：小型合成数据，走与 gears_k562_cv.py 相同的
补丁、自定义划分、uncertainty 模式、训练 1 个 epoch、预测流程，提前发现 MPS / Python 3.14 兼容问题。

用法：GEARS_DEVICE=mps .venv-gears/bin/python -B code/models/gears_smoke_local.py
数据目录：/Users/bioguo/project/temp/gears_smoke（测试完可删除；GO 相关文件下载到同一目录）
"""
import os
import pathlib
import pickle
import sys
import time

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import gears_k562_cv as g  # noqa: E402

T = pathlib.Path("/Users/bioguo/project/temp/gears_smoke")


def main():
    g.patch_gears()
    g.patch_pyg()
    import anndata as ad
    import pandas as pd
    import scipy.sparse as sp
    import torch
    from gears import PertData, GEARS
    T.mkdir(parents=True, exist_ok=True)
    genes_all = np.load(pathlib.Path(__file__).resolve().parents[2] / "data" / "replogle2022" / "k562ess" / "k562ess_agg.npz")["genes"].astype(str)
    pd_ = PertData(str(T))  # 下载 gene2go_all.pkl
    in_go = [x for x in genes_all if x in pd_.gene2go]
    rng = np.random.default_rng(0)
    genes = sorted(rng.choice(in_go, 500, replace=False).tolist())
    perts = sorted(rng.choice(genes, 20, replace=False).tolist())
    conds = ["ctrl"] * 600 + sum([[f"{p}+ctrl"] * 40 for p in perts], [])
    X = rng.poisson(1.0, (len(conds), len(genes))).astype(np.float32)
    for i, c in enumerate(conds):  # 给每个扰动一点效应
        if c != "ctrl":
            X[i, genes.index(c.split("+")[0])] = 0
    X = sp.csr_matrix(np.log1p(X))
    a = ad.AnnData(X=X, obs=pd.DataFrame({"condition": conds, "cell_type": "K562"}, index=[f"c{i}" for i in range(len(conds))]),
                   var=pd.DataFrame({"gene_name": genes}, index=genes))
    if not (T / "smoke" / "perturb_processed.h5ad").exists():
        pd_.new_data_process(dataset_name="smoke", adata=a)  # 官方路径：补齐 uns 中的 DE / 非零基因信息
    pd_ = PertData(str(T))
    pd_.load(data_path=str(T / "smoke"))
    avail = sorted(set(pd_.adata.obs["condition"].astype(str)) - {"ctrl"})
    split = {"test": avail[:4], "val": avail[4:6], "train": avail[6:] + ["ctrl"]}
    with open(T / "split.pkl", "wb") as fh:
        pickle.dump(split, fh)
    pd_.prepare_split(split="custom", seed=1, split_dict_path=str(T / "split.pkl"))
    pd_.train_gene_set_size = 0.75
    pd_.get_dataloader(batch_size=32, test_batch_size=128)
    dev = os.environ.get("GEARS_DEVICE", "mps" if torch.backends.mps.is_available() else "cpu")
    print("设备：", dev)
    m = GEARS(pd_, device=dev)
    m.model_initialize(hidden_size=64, uncertainty=True)
    t = time.time()
    m.train(epochs=1)
    print(f"训练 1 个 epoch：{time.time() - t:.1f} 秒（{len(pd_.dataloader['train_loader'])} 个 batch）")
    pred, unc = m.predict([[p.split("+")[0]] for p in split["test"]])
    k = list(pred)[0]
    print("预测完成：", len(pred), "个扰动；向量长度", len(pred[k]), "；不确定性示例", round(float(unc[k]), 4))


if __name__ == "__main__":
    main()
