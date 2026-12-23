"""
c1_axis_technical.py —— 审稿意见 R2-M5：HEK293T 的非靶向主轴是 guide 特异的生物学响应，还是技术轴？

数据：data/xatlas_agg_v2/xatlas_hek293t_agg.npz（按 guide 对聚合，批次匹配后的 log 归一化表达之和；无逐细胞 UMI 数）
1. 主轴载荷最高 / 最低的基因；GO 富集（Fisher 精确检验，Benjamini–Hochberg）
2. 主轴得分与技术协变量的 Spearman：细胞数；线粒体基因（MT-）平均表达（线粒体比例的代理）；核糖体蛋白基因（RPL / RPS）
   平均表达；读出基因总表达（总 log 表达，文库复杂度的代理）；所在测序批次数与最大批次占比（批次组成）
3. 样本外：主轴只用随机一半非靶向 guide 估计，在另一半上评估伪扰动信度（投影前 / 后），重复 20 次
输出：results/c1/axis_technical.txt
运行：.venv/bin/python -I -B code/analysis/c1_axis_technical.py
"""
import pathlib
import pickle
import sys

import numpy as np
from scipy.stats import fisher_exact, spearmanr

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import k562_phase3_minimal as p3  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[2]


def sbc(a, b):
    a, b = a - a.mean(1, keepdims=True), b - b.mean(1, keepdims=True)
    r = (a * b).sum(1) / np.sqrt((a * a).sum(1) * (b * b).sum(1))
    return 2 * r / (1 + r)


def proj(X, v):
    return X - (X @ v)[..., None] * v


def axis(H):
    X = H.mean(1)
    return np.linalg.svd(X - X.mean(0), full_matrices=False)[2][0]


def bh(p):
    p = np.asarray(p)
    o = np.argsort(p)
    q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[o] = np.minimum(q, 1)
    return out


def main():
    z = np.load(ROOT / "data" / "xatlas_agg_v2" / "xatlas_hek293t_agg.npz", allow_pickle=True)
    S, N = p3.batch_matched(z, z["S"].astype(float)), z["N"]
    genes = z["genes"].astype(str)
    ntc = np.where((z["guide_target"].astype(str) == "non-targeting") & (N.min(1) >= 10))[0]
    H = S[ntc] / N[ntc][:, :, None]
    H = H - H.mean(0, keepdims=True)
    v = axis(H)
    X = H.mean(1)
    if np.corrcoef(X @ v, N[ntc].sum(1))[0, 1] < 0:  # 方向约定：得分与细胞数正相关
        v = -v
    score = X @ v
    out = [f"HEK293T：{len(ntc)} 个非靶向 guide 对（每半 ≥ 10 个细胞），{len(genes)} 个读出基因"]
    o = np.argsort(v)
    out.append("载荷最负的 20 个基因：" + " ".join(genes[o[:20]]))
    out.append("载荷最正的 20 个基因：" + " ".join(genes[o[::-1][:20]]))
    mt = np.char.startswith(genes, "MT-")
    rb = np.char.startswith(genes, "RPL") | np.char.startswith(genes, "RPS")
    out.append(f"MT- 基因 {mt.sum()} 个，载荷中位 {np.median(v[mt]):+.4f}；RPL/RPS 基因 {rb.sum()} 个，载荷中位 {np.median(v[rb]):+.4f}"
               f"（全部基因载荷 SD {v.std():.4f}）")
    # GO 富集：载荷前 / 后 200 个基因
    g2go = pickle.load(open(ROOT / "data" / "gears_local" / "gene2go_all.pkl", "rb"))
    uni = [g for g in genes if g in g2go]
    term_genes = {}
    for g in uni:
        for t in g2go[g]:
            term_genes.setdefault(t, set()).add(g)
    terms = {t: s for t, s in term_genes.items() if 10 <= len(s) <= 500}
    for lab, sel in [("载荷最负 200", genes[o[:200]]), ("载荷最正 200", genes[o[::-1][:200]])]:
        sel = set(sel) & set(uni)
        res = []
        for t, s in terms.items():
            a = len(sel & s)
            if a < 3:
                continue
            tab = [[a, len(sel) - a], [len(s) - a, len(uni) - len(s) - len(sel) + a]]
            res.append((t, a, len(s), fisher_exact(tab, alternative="greater")[1]))
        q = bh([r[3] for r in res]) if res else []
        top = sorted(zip(res, q), key=lambda x: x[0][3])[:8]
        out.append(f"{lab}（{len(sel)} 个有 GO 注释）的 GO 富集（前 8，q = BH 校正）：" +
                   "；".join(f"{t} {a}/{n} q={qq:.1e}" for (t, a, n, _), qq in top))
    # 技术协变量
    Sraw = z["S"].astype(float)[ntc].sum(1) / N[ntc].sum(1)[:, None]
    NB = z["NB"][ntc].sum(1).astype(float)
    cov = {"细胞数": N[ntc].sum(1), "MT- 平均表达": Sraw[:, mt].mean(1), "RPL/RPS 平均表达": Sraw[:, rb].mean(1),
           "读出基因总表达": Sraw.sum(1), "所在批次数": (NB > 0).sum(1), "最大批次占比": NB.max(1) / NB.sum(1)}
    out.append("主轴得分与技术协变量的 Spearman：" + "；".join(f"{k} {spearmanr(score, c)[0]:+.2f}" for k, c in cov.items()))
    # 样本外：一半 guide 估计主轴，另一半评估
    rng = np.random.default_rng(0)
    before, after_out, after_in = [], [], []
    for _ in range(20):
        perm = rng.permutation(len(ntc))
        A, B = perm[: len(ntc) // 2], perm[len(ntc) // 2:]
        vA = axis(H[A])
        h0, h1 = H[B, 0], H[B, 1]
        before.append(np.median(sbc(h0, h1)))
        after_out.append(np.median(sbc(proj(h0, vA), proj(h1, vA))))
        after_in.append(np.median(sbc(proj(h0, v), proj(h1, v))))
    out.append(f"样本外 NTC 回归（20 次，主轴只用另一半 guide 估计）：伪扰动信度中位 {np.mean(before):.3f} → {np.mean(after_out):.3f}"
               f"（用全部 guide 估计的主轴：{np.mean(after_in):.3f}）")
    txt = "\n".join(out)
    print(txt)
    (ROOT / "results" / "c1" / "axis_technical.txt").write_text(txt + "\n")


if __name__ == "__main__":
    main()
