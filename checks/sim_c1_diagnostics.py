"""
sim_c1_diagnostics.py —— C1 诊断规则的模拟验证

问题：在没有克隆标记的筛选里，(1) 伪扰动检验能否发现随机对半信度的膨胀；(2) "NTC 回归能否消除膨胀"能否区分
低秩背景轴与各向同性的克隆膨胀；(3) 剂量—反应（伪扰动信度 vs 细胞数）告诉我们什么；(4) NTC 回归对真实信度的代价。

生成模型（每个细胞：表达 = 扰动效应 δ + 所属克隆的偏移 + 独立噪声 σ = 1；每条 guide 的细胞按克隆多项分配，
再随机分到两半，所以两半共享克隆）。直接对每半的和抽样，不逐细胞模拟：
  克隆偏移  各向同性 u ~ N(0, σ_c² I)；或沿固定方向 v 的低秩偏移 z·v，z ~ N(0, σ_a²)
  克隆数    固定 K = 5；或随细胞数增长 K = N / 20
情形：clean、iso-Kfix（经典克隆膨胀）、iso-Kscale、axis-Kfix、axis-Kscale（类似 HEK293T）、mixed（iso-Kfix + axis-Kscale）
诊断：完全复用 c1_diagnostics.diagnose（留一对照、单条非靶向 guide 作伪扰动、每半分别估主轴、对齐后投影）
代价：靶基因（δ 中 f = 0 或 20% 的能量沿 v）的 NTC 回归前 / 后 RH-SB 与真值 ρ_true = s²/(s² + 1/N) 的差（真值不含克隆分量）
运行：.venv/bin/python -I -B checks/sim_c1_diagnostics.py > checks/sim_c1_diagnostics.log
"""
import pathlib
import sys

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code" / "analysis"))
import k562_phase3_minimal as p3  # noqa: E402
from c1_diagnostics import diagnose, pear  # noqa: E402

G, M, T, REPS = 500, 300, 200, 10
SC = {  # 名称：(各向同性 σ_c², 各向同性 K 规则, 主轴 σ_a², 主轴 K 规则)
    "clean": (0, None, 0, None),
    "iso-Kfix": (0.054, "fix", 0, None),
    "iso-Kscale": (0.054, "scale", 0, None),
    "axis-Kfix": (0, None, 3.5, "fix"),
    "axis-Kscale": (0, None, 3.5, "scale"),
    "mixed": (0.054, "fix", 3.5, "scale"),
}


def n_clones(rule, n):
    return 5 if rule == "fix" else max(2, int(round(n / 20)))


def half_sums(rng, n, delta, v, sc):
    """一条 guide 两半的表达和与细胞数。"""
    s_iso, k_iso, s_ax, k_ax = sc
    out = np.zeros((2, G))
    nh = None
    # 两套克隆结构独立（混合情形中一套各向同性、一套沿主轴）
    for var, rule, axis in ((s_iso, k_iso, False), (s_ax, k_ax, True)):
        if var == 0:
            continue
        K = n_clones(rule, n)
        cnt = rng.multinomial(n, np.ones(K) / K)
        h0 = rng.binomial(cnt, 0.5) if nh is None else None
        if nh is None:
            parts = np.stack([h0, cnt - h0])
            nh = parts.sum(1)
        else:  # 第二套克隆按同样的两半细胞数独立分配
            parts = np.stack([rng.multinomial(nh[0], np.ones(K) / K), rng.multinomial(nh[1], np.ones(K) / K)])
        shift = (rng.normal(0, np.sqrt(var), K)[:, None] * v[None]) if axis else rng.normal(0, np.sqrt(var), (K, G))
        out += parts @ shift
    if nh is None:
        h0 = rng.binomial(n, 0.5)
        nh = np.array([h0, n - h0])
    out += nh[:, None] * delta[None] + rng.normal(0, 1, (2, G)) * np.sqrt(nh)[:, None]
    return out, nh


def one(rng, sc, f_axis):
    v = rng.normal(size=G)
    v -= v.mean()
    v /= np.linalg.norm(v)
    n_all = np.clip(np.round(rng.lognormal(np.log(100), 0.6, M + T)), 20, 600).astype(int)
    s2 = rng.uniform(0, 0.2, T)
    S = np.zeros((M + T, 2, G))
    N = np.zeros((M + T, 2), int)
    deltas = []
    for k in range(M + T):
        if k < M:
            d = np.zeros(G)
        else:
            d = rng.normal(0, np.sqrt(s2[k - M]), G)
            if f_axis:  # 把 f 的能量放到 v 方向
                d = np.sqrt(1 - f_axis) * (d - (d @ v) * v) + np.sqrt(f_axis) * np.linalg.norm(d) * v
            deltas.append(d)
        S[k], N[k] = half_sums(rng, n_all[k], d, v, sc)
    is_ntc = np.r_[np.ones(M, bool), np.zeros(T, bool)]
    res, vhat, (c0, c1) = diagnose(S, N, is_ntc, return_axis=True)
    tgt = np.arange(M, M + T)
    rho_true = s2 / (s2 + 1 / n_all[tgt])
    rh, rhc = [], []
    for k in tgt:
        h0, h1 = S[k, 0] / N[k, 0] - c0, S[k, 1] / N[k, 1] - c1
        rh.append(p3.sb(pear(h0, h1)))
        rhc.append(p3.sb(pear(h0 - (h0 @ vhat) * vhat, h1 - (h1 @ vhat) * vhat)))
    rh, rhc = np.array(rh), np.array(rhc)
    res.update(axis_cos=abs(vhat @ v), bias=np.median(rh - rho_true), bias_c=np.median(rhc - rho_true),
               rmse=np.sqrt(np.mean((rh - rho_true) ** 2)), rmse_c=np.sqrt(np.mean((rhc - rho_true) ** 2)))
    return res


if __name__ == "__main__":
    rng = np.random.default_rng(20261127)
    rows = []
    for name, sc in SC.items():
        for f in (0.0, 0.2):
            for r in range(REPS):
                rows.append(dict(scenario=name, f_axis=f, rep=r, **one(rng, sc, f)))
        print(f"{name} 完成", file=sys.stderr)
    df = pd.DataFrame(rows)
    df.to_csv(ROOT / "checks" / "sim_c1_diagnostics.csv", index=False)
    print(f"G = {G} 个基因，{M} 条非靶向 guide + {T} 个靶基因，细胞数对数正态（中位 100，20–600），{REPS} 次重复；各列为重复间均值")
    print("伪扰动：RH 中位 / ≥0.5 比例 / 剂量 ρs / PC1 占比 / NTC 回归后 RH 中位；主轴余弦 = |估计主轴 · 真主轴|")
    print("靶基因：中位偏差（RH − ρ_true）与 RMSE，NTC 回归前 → 后；f = 靶基因效应中沿主轴的能量比例")
    g = df.groupby(["scenario", "f_axis"], sort=False).mean(numeric_only=True)
    print(f"\n{'情形':<12}{'f':>4}{'RH中位':>8}{'≥0.5':>7}{'剂量ρs':>8}{'PC1':>7}{'回归后':>8}{'主轴cos':>8}"
          f"{'偏差 前→后':>16}{'RMSE 前→后':>16}")
    for (name, f), r in g.iterrows():
        print(f"{name:<12}{f:>4.1f}{r.rh_med:>8.3f}{r.rh_05:>7.1%}{r.dose:>+8.2f}{r.pc1:>7.3f}{r.rh_c_med:>8.3f}{r.axis_cos:>8.2f}"
              f"{r.bias:>+8.3f}→{r.bias_c:>+6.3f}{r.rmse:>8.3f}→{r.rmse_c:>6.3f}")
