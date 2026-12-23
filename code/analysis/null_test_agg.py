"""
null_test_agg.py —— 从已聚合的 *_agg.npz 做伪靶基因零效应检验（与 extract_k562_replogle.py 末尾的检验相同）
用于在 Colab 上聚合、本地没有逐细胞数据的筛选（X-Atlas/Orion）。文件含批次信息时用批次匹配的对照。

伪靶基因 = 两个不同的非靶向 guide（对）合并，真值信度 = 0；对照 = 其余非靶向 guide。
RH_SB：随机对半（按细胞的随机比特）+ Spearman-Brown；G_SB：两条 guide 之间的相关（克隆独立）
运行：.venv/bin/python -I -B code/analysis/null_test_agg.py <agg.npz> [NTC 回归的主成分数，默认 0]
输出：与输入同目录的 <prefix>[_ntc<k>]_null_test.csv、<prefix>[_ntc<k>]_targets.csv
"""
import pathlib
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from k562_phase3_minimal import batch_matched, ntc_regression  # noqa: E402

SEED = 20261123


def sb(r):
    return 2 * r / (1 + r)


def pearson(a, b):
    a, b = a - a.mean(), b - b.mean()
    return float(a @ b / np.sqrt((a @ a) * (b @ b)))


def main(path):
    path = pathlib.Path(path)
    pre = path.name.removesuffix("_agg.npz")
    z = np.load(path, allow_pickle=True)
    S, N = z["S"].astype(np.float64), z["N"].astype(np.int64)
    ntc_pcs = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    guides, g_target = z["guides"].astype(str), z["guide_target"].astype(str)
    is_ntc = g_target == "non-targeting"
    nk = N.sum(1)
    ntc = np.where(is_ntc & (nk >= 10))[0]
    rng = np.random.default_rng(SEED)
    n_pair = min(100, len(ntc) // 4)
    pseudo = rng.choice(ntc, 2 * n_pair, replace=False)
    ctrl = np.setdiff1d(ntc, pseudo)
    if "NB" in z.files:  # 批次匹配对照（agg_xatlas.py v2）
        S = batch_matched(z, S)
        if ntc_pcs > 0:  # NTC 回归的方向只用对照 guide 估计，伪靶基因不参与
            S = ntc_regression(z, S, ntc_pcs, exclude=pseudo)

    def mean(ks, rs):
        return S[ks][:, rs].sum((0, 1)) / N[ks][:, rs].sum()

    c0, c1 = mean(ctrl, [0]), mean(ctrl, [1])
    rows = []
    for i in range(n_pair):
        a, b = pseudo[2 * i], pseudo[2 * i + 1]
        rows.append(dict(pseudo=f"PSEUDO{i:03d}", guide_a=guides[a], guide_b=guides[b], n_cells=int(nk[a] + nk[b]),
                         RH_SB=sb(pearson(mean([a, b], [0]) - c0, mean([a, b], [1]) - c1)),
                         G_SB=sb(pearson(mean([a], [0, 1]) - c0, mean([b], [0, 1]) - c1))))
    nt = pd.DataFrame(rows)
    tag = f"{pre}_ntc{ntc_pcs}" if ntc_pcs else pre  # NTC 回归的结果单独存，不覆盖未校正的
    nt.to_csv(path.parent / f"{tag}_null_test.csv", index=False)
    trows = [dict(guide=guides[k], target=g_target[k], n_cells=int(nk[k]),
                  RH_SB=sb(pearson(mean([k], [0]) - c0, mean([k], [1]) - c1)))
             for k in np.where(~is_ntc & (N.min(1) >= 2))[0]]
    tg = pd.DataFrame(trows)
    tg.to_csv(path.parent / f"{tag}_targets.csv", index=False)
    print(f"{pre}: 伪靶基因 {len(nt)} 个（每个约 {nt.n_cells.median():.0f} 个细胞），对照 guide {len(ctrl)} 个")
    print(f"  伪靶基因 RH_SB 中位数 {nt.RH_SB.median():.3f}，≥ 0.5 的比例 {(nt.RH_SB >= 0.5).mean():.1%}，"
          f"最大 {nt.RH_SB.max():.3f}；G_SB 中位数 {nt.G_SB.median():.3f}")
    print(f"  靶 guide {len(tg)} 个：RH_SB 中位数 {tg.RH_SB.median():.3f}，≥ 0.5 的比例 {(tg.RH_SB >= 0.5).mean():.1%}")


if __name__ == "__main__":
    main(sys.argv[1])
