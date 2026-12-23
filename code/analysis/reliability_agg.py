"""
reliability_agg.py —— 从 extract_zhu_stream.py 的聚合结果（<name>_agg.npz）计算逐扰动信度。

估计量（定义见 checks/S1_results.md）
  RH-SB     随机对半：按细胞随机比特 r 拆两半（扰动与对照各自拆），corr 后做 Spearman-Brown
  G-SB      sgRNA 对半：两条 guide 各一半，对照按 r 拆，corr 后 Spearman-Brown（要求靶基因恰有 2 条 guide）
  A-naive   解析信度，均值方差 = sum_k p_k^2 s_k^2 / n_k + 对照方差（细胞可交换假设，受克隆膨胀）
  A-cdh2cm  每条 guide 效应 = TRBC 两类均值的等权平均；方差 = E[(m0 - m1 - 类别差)^2]/4；
            对照 = 类别平衡均值，方差用对照 guide 层面的聚类稳健估计（约 900 条对照 guide，簇足够多）
聚合量约定：S[k, cls*2 + r, gene]（cls ∈ {0,1,2}，2 = 未分类）、N[k, cls*2 + r]、Q[k, gene]（全部保留细胞的平方和）
"""
from __future__ import annotations

import numpy as np


def spearman_brown(r: float, k: float = 2) -> float:
    return k * r / (1 + (k - 1) * r)


def pearson(a, b) -> float:
    a = a - a.mean()
    b = b - b.mean()
    den = np.sqrt((a @ a) * (b @ b))
    return float(a @ b / den) if den > 0 else np.nan


class AggData:
    """包装一个聚合文件，提供按 guide / 类别 / 随机比特求均值的工具。"""

    def __init__(self, path: str):
        z = np.load(path, allow_pickle=False)
        self.S, self.N, self.Q = z["S"].astype(np.float64), z["N"].astype(np.int64), z["Q"].astype(np.float64)
        self.guides = z["guide_cats"].astype(str)
        self.gtype = z["guide_type"].astype(str)
        self.target = z["guide_target"].astype(str)
        self.genes = z["panel_genes"].astype(str)
        self.is_ctrl = np.char.find(np.char.lower(self.gtype), "non") >= 0

    # -- 基本量 --
    def sum_n(self, k, codes):
        return self.S[k][codes].sum(0), int(self.N[k][codes].sum())

    def mean(self, ks, codes):
        s = sum(self.S[k][codes].sum(0) for k in ks)
        n = sum(int(self.N[k][codes].sum()) for k in ks)
        return (s / n if n > 0 else None), n

    def targets(self, min_guides=1):
        """靶基因 -> 该靶基因的 guide 下标（只含 targeting guide）。"""
        out = {}
        for k in np.where(~self.is_ctrl)[0]:
            out.setdefault(self.target[k], []).append(k)
        return {t: ks for t, ks in out.items() if len(ks) >= min_guides}


ALL = [0, 1, 2, 3, 4, 5]
R0, R1 = [0, 2, 4], [1, 3, 5]
R0C, R1C = [0, 2], [1, 3]  # 只用已分类（TRBC 类别 0/1）细胞的随机对半
CLS0, CLS1 = [0, 1], [2, 3]


def control_stats(d: AggData, ctrl_idx):
    """对照：全部细胞均值、按 r 的两半均值、TRBC 类别平衡均值及其方差（对照 guide 层面 CR1）、细胞层面 naive 方差。"""
    ks = list(ctrl_idx)
    mu, n = d.mean(ks, ALL)
    h0, _ = d.mean(ks, R0)
    h1, _ = d.mean(ks, R1)
    h0c, _ = d.mean(ks, R0C)
    h1c, _ = d.mean(ks, R1C)
    c0, n0 = d.mean(ks, CLS0)
    c1, n1 = d.mean(ks, CLS1)
    # 类别平衡均值的方差：对每个类别，对照 guide 层面聚类稳健估计
    var_bal = np.zeros(d.S.shape[2])
    for codes, cbar, ntot in ((CLS0, c0, n0), (CLS1, c1, n1)):
        terms, J = [], 0
        for k in ks:
            s, nk = d.sum_n(k, codes)
            if nk == 0:
                continue
            terms.append(s - nk * cbar)  # 第 k 簇的残差和
            J += 1
        T = np.array(terms)
        var_bal += (T ** 2).sum(0) / ntot ** 2 * J / (J - 1) / 4
    # naive：全部对照细胞视为独立
    s_all = sum(d.S[k].sum(0) for k in ks)
    q_all = sum(d.Q[k] for k in ks)
    s2 = (q_all - s_all ** 2 / n) / (n - 1)
    return dict(mu=mu, n=n, h0=h0, h1=h1, h0c=h0c, h1c=h1c, bal=(c0 + c1) / 2, var_bal=var_bal, var_naive=s2 / n)


def class_diff(d: AggData, ks_all, min_cells=3):
    """全局 TRBC 类别差 = 全部（有两类细胞的）guide 的 (m0 - m1) 平均。"""
    diffs = []
    for k in ks_all:
        m0, n0 = d.mean([k], CLS0)
        m1, n1 = d.mean([k], CLS1)
        if n0 >= min_cells and n1 >= min_cells:
            diffs.append(m0 - m1)
    return np.mean(diffs, 0)


def estimate_target(d: AggData, ks, ctrl, cdiff, min_cells=3):
    """一个靶基因（guide 下标列表 ks）的四种信度估计。"""
    res = {}
    # RH-SB
    a0, _ = d.mean(ks, R0)
    a1, _ = d.mean(ks, R1)
    rh = pearson(a0 - ctrl["h0"], a1 - ctrl["h1"]) if a0 is not None and a1 is not None else np.nan
    res["RH-half"], res["RH-SB"] = rh, spearman_brown(rh)
    # 同一批已分类细胞上的随机对半（与 A-cdh2cm 用同样的细胞，公平比较）
    b0, nb0 = d.mean(ks, R0C)
    b1, nb1 = d.mean(ks, R1C)
    res["RH-SB-cls"] = (spearman_brown(pearson(b0 - ctrl["h0c"], b1 - ctrl["h1c"]))
                        if nb0 >= min_cells and nb1 >= min_cells else np.nan)
    # G-SB（恰 2 条 guide）
    if len(ks) == 2:
        g0, _ = d.mean([ks[0]], ALL)
        g1, _ = d.mean([ks[1]], ALL)
        gh = pearson(g0 - ctrl["h0"], g1 - ctrl["h1"])
        res["G-half"], res["G-SB"] = gh, spearman_brown(gh)
        q0, nq0 = d.mean([ks[0]], CLS0 + CLS1)
        q1, nq1 = d.mean([ks[1]], CLS0 + CLS1)
        res["G-SB-cls"] = (spearman_brown(pearson(q0 - ctrl["h0c"], q1 - ctrl["h1c"]))
                           if nq0 >= min_cells and nq1 >= min_cells else np.nan)
    else:
        res["G-half"] = res["G-SB"] = res["G-SB-cls"] = np.nan
    # A-naive
    n_k = np.array([d.N[k].sum() for k in ks], float)
    p_k = n_k / n_k.sum()
    mu, _ = d.mean(ks, ALL)
    delta = mu - ctrl["mu"]
    v = ctrl["var_naive"].copy()
    for p, k, nk in zip(p_k, ks, n_k):
        if nk < 2:
            v = np.full_like(v, np.nan)
            break
        s = d.S[k].sum(0)
        s2 = (d.Q[k] - s ** 2 / nk) / (nk - 1)
        v += p ** 2 * s2 / nk
    res["A-naive"] = 1 - v.mean() / delta.var(ddof=1)
    # A-cdh2cm
    halves = []
    for k in ks:
        m0, n0 = d.mean([k], CLS0)
        m1, n1 = d.mean([k], CLS1)
        if n0 < min_cells or n1 < min_cells:
            halves = None
            break
        halves.append((m0, m1))
    if halves is None:
        res["A-cdh2cm"] = np.nan
    else:
        dl = sum(p * (m0 + m1) / 2 for p, (m0, m1) in zip(p_k, halves)) - ctrl["bal"]
        vv = ctrl["var_bal"] + sum(p ** 2 * (m0 - m1 - cdiff) ** 2 / 4 for p, (m0, m1) in zip(p_k, halves))
        res["A-cdh2cm"] = 1 - vv.mean() / dl.var(ddof=1)
        res["_delta_cdh2cm"] = dl
    res["_delta"] = delta
    return res
