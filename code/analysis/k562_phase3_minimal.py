"""
k562_phase3_minimal.py —— 阶段 3 最小端到端：K562 essential 上的模型预测、逐扰动准确度与第一批真实 C2 分析。

数据：data/replogle2022/k562ess/k562ess_agg.npz（按 guide 聚合的 log1p CP10K 和，随机比特 r 两半）
单位：靶基因（同一靶基因的多个文库元件合并）；对照 = 全部 97 条非靶向 guide。
评估时去掉靶基因本身（CRISPRi 的靶基因敲低会让相关被平凡地抬高）。

模型（5 折交叉拟合：每个靶基因都在"未见过它"的模型下得到预测）
  mean     训练集靶基因 delta 的均值
  linear   Ahlmann-Eltze 线性模型（已与原 R 代码核对，见 fit_linear 注释）。K=10，λ=0.1
准确度
  r      Pearson(预测 delta, 观测 delta)
  r_c    中心化后的 Pearson：两者都减去训练集平均 delta（只看扰动特异部分，参考 Systema / Delta Gap）
  η, η_c = r / sqrt(ρ̂)，ρ̂ = 随机对半 + Spearman-Brown（对照按 r 拆；中心化版本用中心化的两半）
置信度（越大越可信）
  norm     预测 delta 的范数（"跟踪效应幅度"）
  nn       −min 余弦距离(预测 delta, 训练集观测 delta)（arXiv 2611.05849 的 predicted-NN-distance）
  emb      −靶基因嵌入到训练靶基因嵌入的最小欧氏距离（新颖度）
  ncells   细胞数（看到响应之前就已知）
  basal    靶基因在对照中的平均表达（测量前可得）
  rho      实测信度 ρ̂（oracle，只用于诊断）
C2 分析：Spearman(C, r)、Spearman(C, η)、偏 Spearman(C, r | ρ̂)、AUGRC(1 − r)
运行：.venv/bin/python -I -B code/analysis/k562_phase3_minimal.py [聚合文件] [输出目录]
输出：<输出目录>/per_target.csv（默认 results/k562_phase3），屏幕汇总由调用方 tee 到 summary.txt
其他细胞系（RPE1 / HepG2 / Jurkat）用 data/scperturb_agg/ 下的聚合文件
"""
import pathlib

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "k562_phase3"
SEED, N_FOLD, K, LAM = 20261123, 5, 10, 0.1


def rank(x):
    return np.argsort(np.argsort(x)).astype(float)


def spearman(a, b):
    return float(np.corrcoef(rank(a), rank(b))[0, 1])


def partial_spearman(a, b, z):
    ra, rb, rz = rank(a), rank(b), rank(z)
    Z = np.c_[np.ones_like(rz), rz]
    ea = ra - Z @ np.linalg.lstsq(Z, ra, rcond=None)[0]
    eb = rb - Z @ np.linalg.lstsq(Z, rb, rcond=None)[0]
    return float(np.corrcoef(ea, eb)[0, 1])


def augrc(conf, err):
    e = np.asarray(err, float)[np.argsort(-np.asarray(conf, float), kind="stable")]
    return float(np.mean(np.cumsum(e) / len(e)))


def rowcorr(A, B, mask):
    """逐行 Pearson，mask[i, j] = False 的位置不参与（去掉靶基因本身）。"""
    out = np.empty(len(A))
    for i in range(len(A)):
        a, b = A[i][mask[i]], B[i][mask[i]]
        a, b = a - a.mean(), b - b.mean()
        out[i] = a @ b / np.sqrt((a @ a) * (b @ b))
    return out


def sb(r):
    return 2 * r / (1 + r)


def ntc_regression(z, S, k: int = 1, exclude=None, inplace: bool = False) -> np.ndarray:
    """NTC 回归：从所有 delta 中投影掉前 k 个非靶向 guide 对 delta 的主成分（批次匹配后调用）。
    消除的是在全部细胞中都存在、与具体扰动无关的背景变异轴（如 HEK293T 的第一轴，占 NTC 方差 20%）。
    与批次匹配不同：这里用的是 delta 的方向，不是均值；校正后 NTC 均值仍为 0。
    exclude：估计主成分时排除的组（伪靶基因检验用，避免伪靶基因自己参与估计校正方向）。
    风险：靶基因真实效应中落在该方向上的部分也被去掉（只去 1 个方向，占 11,411 维中的 1 维）。"""
    is_ntc = (z["guide_target"].astype(str) == "non-targeting")
    nk = z["N"].sum(1)
    ntc = np.setdiff1d(np.where(is_ntc & (nk >= 10))[0], [] if exclude is None else exclude)
    # 对每半分别计算主成分，取两半的均值方向（确保两半一致）
    PCs = []
    for h in (0, 1):
        X = S[ntc, h] / np.maximum(z["N"][ntc, h, None].astype(float), 1)
        X = X - X.mean(0)
        _, _, Vh = np.linalg.svd(X, full_matrices=False)
        if PCs:  # SVD 的符号任意：把第 1 半的方向对齐到第 0 半
            Vh[:k] *= np.sign(np.sum(Vh[:k] * PCs[0], axis=1, keepdims=True))
        PCs.append(Vh[:k])
    P = (PCs[0] + PCs[1]) / 2  # (k, G)
    P = P / np.linalg.norm(P, axis=1, keepdims=True)
    out = S if inplace else S.copy()  # inplace：全基因组文件（约 2 万组）时避免多一份副本
    for h in (0, 1):
        proj = ((out[:, h] @ P.T) / np.maximum(z["N"][:, h, None].astype(float), 1)) @ P  # 在归一化方向上的投影（逐行除以细胞数）
        out[:, h] -= proj * z["N"][:, h, None].astype(float)
    return out


def batch_matched(z, S, inplace: bool = False):
    """批次匹配：每个 (组, 半) 减去其细胞所在批次、同一随机半的对照均值之和（agg_xatlas.py v2 的 NB / CB / NCB）。
    返回校正后的和；之后对照组的平均 delta ≈ 0，下游照常减全局对照均值（只去掉 ≈ 0 的残差）。
    某批次某一半没有对照细胞时用该批次两半合并的均值。"""
    NB, CB, NCB = z["NB"].astype(np.float64), z["CB"].astype(np.float64), z["NCB"].astype(np.float64)
    both = CB.sum(1) / np.maximum(NCB.sum(1), 1)[:, None]
    out = S if inplace else S.copy()
    for h in (0, 1):
        mu = np.where(NCB[:, h, None] > 0, CB[:, h] / np.maximum(NCB[:, h], 1)[:, None], both)
        out[:, h] -= NB[:, h] @ mu
    return out


def load(path=None, ntc_pcs: int = 0):
    """读取按 guide（或靶基因）聚合的文件（extract_k562_replogle.py / agg_xatlas.py 的输出）；默认 K562 essential。
    文件含批次信息（NB）时用批次匹配的 delta；返回的 baseline 始终是未校正的对照平均表达（线性模型与 basal 用）。"""
    z = np.load(path or ROOT / "data" / "replogle2022" / "k562ess" / "k562ess_agg.npz", allow_pickle=True)
    S, N = z["S"].astype(np.float64), z["N"].astype(np.int64)
    tgt, genes = z["guide_target"].astype(str), z["genes"].astype(str)
    ctrl = tgt == "non-targeting"
    raw_ctrl = S[ctrl].sum((0, 1)) / N[ctrl].sum()
    if "NB" in z.files:
        S = batch_matched(z, S, inplace=True)  # S 是本函数自己的副本（astype），原地修改不影响调用方
        if ntc_pcs > 0:
            S = ntc_regression(z, S, ntc_pcs, inplace=True)
    c_all = S[ctrl].sum((0, 1)) / N[ctrl].sum()
    c0, c1 = S[ctrl][:, 0].sum(0) / N[ctrl][:, 0].sum(), S[ctrl][:, 1].sum(0) / N[ctrl][:, 1].sum()
    names = sorted(set(tgt[~ctrl]))
    gidx = {g: i for i, g in enumerate(genes)}
    D, H0, H1, ncell, ncell0 = [], [], [], [], []
    for t in names:
        ks = np.where(tgt == t)[0]
        s, n = S[ks].sum(0), N[ks].sum(0)
        D.append(s.sum(0) / n.sum() - c_all)
        with np.errstate(invalid="ignore", divide="ignore"):  # 某一半没有细胞时为 NaN，由调用方过滤
            H0.append(s[0] / n[0] - c0)
            H1.append(s[1] / n[1] - c1)
        ncell.append(int(n.sum()))
        ncell0.append(int(n[0]))
    df = pd.DataFrame(dict(target=names, n_cells=ncell, n_cells0=ncell0, gene_idx=[gidx.get(t, -1) for t in names]))
    df["basal"] = [raw_ctrl[i] if i >= 0 else np.nan for i in df.gene_idx]
    return df, np.array(D), np.array(H0), np.array(H1), genes, raw_ctrl


def fit_linear(Ytr, ptr_idx, baseline):
    """与 Ahlmann-Eltze 原代码一致（benchmark/src/run_linear_pretrained_model.R，2026-11-23 核对）：
    - 基因嵌入 G = 训练伪 bulk 表达矩阵（基因 × 条件，含对照列）的前 K 个主成分得分（prcomp：按条件中心化）
    - 扰动嵌入 = 被扰动基因在 G 中的行；对照的嵌入为 0、delta 为 0（对照计入训练）
    - K = (GᵀG+λI)⁻¹ Gᵀ (Y−center) B (BᵀB+λI)⁻¹，center = 各基因在训练条件上的平均 delta
    Ytr：扰动 × 基因（训练 delta）；返回 (G, W, center)，预测 delta = G W pᵀ + center"""
    Y = np.vstack([Ytr, np.zeros(Ytr.shape[1])]).T  # 基因 × 条件（最后一列 = 对照）
    X = Y + baseline[:, None]
    Xc = X - X.mean(0, keepdims=True)  # prcomp 默认按列（条件）中心化
    U, s, _ = np.linalg.svd(Xc, full_matrices=False)
    G = U[:, :K] * s[:K]
    B = np.vstack([G[ptr_idx], np.zeros(K)])  # 条件 × K（对照为 0）
    center = Y.mean(1)
    Yc = Y - center[:, None]
    A = np.linalg.solve(G.T @ G + LAM * np.eye(K), G.T @ Yc @ B)
    W = np.linalg.solve(B.T @ B + LAM * np.eye(K), A.T).T
    return G, W, center


def main(path=None, out=OUT, ntc_pcs=0):
    out.mkdir(parents=True, exist_ok=True)
    df, D, H0, H1, genes, baseline = load(path, ntc_pcs=ntc_pcs)
    keep = (df.gene_idx.to_numpy() >= 0) & np.isfinite(H0).all(1) & np.isfinite(H1).all(1)  # 某一半没有细胞的去掉
    df, D, H0, H1 = df[keep].reset_index(drop=True), D[keep], H0[keep], H1[keep]
    n, nG = D.shape
    mask = np.ones((n, nG), bool)
    mask[np.arange(n), df.gene_idx.to_numpy()] = False
    fold = np.random.default_rng(SEED).permutation(n) % N_FOLD
    pred = {"mean": np.zeros_like(D), "linear": np.zeros_like(D)}
    mu_tr = np.zeros_like(D)  # 每个靶基因对应的"训练集平均 delta"（中心化用）
    emb_d, nn = np.zeros(n), {"mean": np.zeros(n), "linear": np.zeros(n)}
    for f in range(N_FOLD):
        tr, te = fold != f, fold == f
        mu = D[tr].mean(0)
        G, W, b = fit_linear(D[tr], df.gene_idx.to_numpy()[tr], baseline)
        P_te, P_tr = G[df.gene_idx.to_numpy()[te]], G[df.gene_idx.to_numpy()[tr]]
        pred["mean"][te] = mu
        pred["linear"][te] = (G @ W @ P_te.T).T + b
        mu_tr[te] = mu
        emb_d[te] = np.min(np.linalg.norm(P_te[:, None, :] - P_tr[None, :, :], axis=2), axis=1)
        Dn = D[tr] / np.linalg.norm(D[tr], axis=1, keepdims=True)
        for m in pred:
            pn = pred[m][te] / np.linalg.norm(pred[m][te], axis=1, keepdims=True)
            nn[m][te] = 1 - (pn @ Dn.T).max(1)
    rho = sb(rowcorr(H0, H1, mask))
    rho_c = sb(rowcorr(H0 - mu_tr, H1 - mu_tr, mask))
    df["rho"], df["rho_c"] = rho, rho_c
    df["delta_norm"] = np.linalg.norm(np.where(mask, D, 0), axis=1)
    for m in pred:
        df[f"r_{m}"] = rowcorr(pred[m], D, mask)
        df[f"rc_{m}"] = rowcorr(pred[m] - mu_tr, D - mu_tr, mask) if m != "mean" else np.nan
        df[f"norm_{m}"] = np.linalg.norm(np.where(mask, pred[m] - (mu_tr if m != "mean" else 0), 0), axis=1)
        df[f"nn_{m}"] = -nn[m]
    df["emb"] = -emb_d
    df.to_csv(out / "per_target.csv", index=False)

    print(f"{pathlib.Path(path).name if path else 'K562 essential'}：{n} 个靶基因（靶基因在读出基因中），{nG} 个基因，5 折交叉拟合")
    print(f"信度 ρ̂（随机对半）中位 {np.median(rho):.3f}，≥0.5 比例 {(rho >= 0.5).mean():.2f}；"
          f"中心化后 ρ̂_c 中位 {np.median(rho_c):.3f}，≥0.5 比例 {(rho_c >= 0.5).mean():.2f}")
    for m in pred:
        line = f"  {m:<7} r 中位 {df[f'r_{m}'].median():.3f}"
        if m != "mean":
            line += f" | r_c 中位 {df[f'rc_{m}'].median():.3f}"
        print(line)
    print(f"  Spearman(r_mean, ρ̂) = {spearman(df.r_mean, rho):.2f}；Spearman(r_linear, ρ̂) = {spearman(df.r_linear, rho):.2f}；"
          f"Spearman(r_c_linear, ρ̂_c) = {spearman(df.rc_linear, rho_c):.2f}")

    for target, rel, lab in [("r_linear", "rho", "线性模型，原始 r"), ("rc_linear", "rho_c", "线性模型，中心化 r_c（扰动特异部分）"),
                             ("r_mean", "rho", "均值基线，原始 r")]:
        m = df[rel] > 0.1  # 极低信度时 η 不稳定
        sub = df[m]
        eta = sub[target] / np.sqrt(sub[rel])
        model = target.split("_")[1]
        conf = {"norm（预测范数）": sub[f"norm_{model}"], "nn（−NN 距离）": sub[f"nn_{model}"], "emb（−嵌入新颖度）": sub["emb"],
                "ncells（细胞数）": sub["n_cells"], "basal（靶基因基线表达）": sub["basal"], "rho（实测信度, oracle）": sub[rel]}
        if model == "mean":
            conf.pop("norm（预测范数）")  # 均值基线的预测范数对所有扰动相同
        print(f"\n### C2：{lab}（ρ̂ > 0.1 的 {m.sum()} 个靶基因）")
        print(f"{'置信度':<22}{'ρs(C,r)':>9}{'ρs(C,η)':>9}{'偏(C,r|ρ̂)':>12}{'AUGRC(1−r)':>12}")
        for k, c in conf.items():
            c = c.to_numpy()
            print(f"{k:<22}{spearman(c, sub[target]):>9.2f}{spearman(c, eta):>9.2f}"
                  f"{partial_spearman(c, sub[target].to_numpy(), sub[rel].to_numpy()):>12.2f}{augrc(c, 1 - sub[target]):>12.3f}")
        print(f"{'随机':<22}{'':>9}{'':>9}{'':>12}{np.mean([augrc(np.random.default_rng(i).normal(size=len(sub)), 1 - sub[target]) for i in range(20)]):>12.3f}")


if __name__ == "__main__":
    import sys
    main(pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else None, pathlib.Path(sys.argv[2]) if len(sys.argv) > 2 else OUT, int(sys.argv[3]) if len(sys.argv) > 3 else 0)
