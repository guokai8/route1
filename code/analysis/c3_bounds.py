"""
c3_bounds.py —— 阶段 4（C3）：逐扰动误差上界（默认 e = 1 − r；敏感性分析可选 1 − r_c 或 MSE）的保形方法比较，严格分裂。

划分：训练池 P（训练模型、拟合 ρ̃ / 尺度 / 分位数 / 权重模型）、校准集 B、测试集 T（在 T 的一半 T2 上评估）
  random      T 400，B 500，P = 其余
  tilt_rho    T 400 偏向实测信度低（对特征接近"隐藏移位"）；B 500 + P 600 按反向倾斜抽样（同分布）
              tilt_rho:λ 指定强度：T ∝ exp(−λ z)、B/P ∝ exp(+λ/2 z)（z = 标准化 ρ̂；默认 λ = 1.2）
  tilt_study  同上，按 GO 注释数倾斜
  half_depth  T 400 随机，但 T 用半深度测量（只用一半细胞：误差、细胞数、实测信度都按半深度）；B 500，P = 其余
              这是看得见的移位（细胞数在特征里），模拟"新筛选测得更浅"
              深度匹配（只在 half_depth 下）：已知新筛选的深度时，把校准数据也降到同样深度
                DM-*      校准集 B 用半深度测量（误差、细胞数、实测信度），P 不变
                DMA-*     另把 P 扩增一份半深度副本（尺度模型 / ρ̃ 学到深度效应；交叉拟合按基因分组，副本不跨折）
  family      T = 一个 GO 家族（20 个，40–150 个靶基因，彼此 Jaccard < 0.2），B 500，P = 其余；模型训练时没见过该家族
方法（前瞻：只用测量前特征）
  SCP         分数 = e
  NCP-model   分数 = e / σ(nn, norm, emb)
  NCP-design  分数 = e / σ(ρ̃_design, 模型侧, go_n)          ρ̃_design：(log 细胞数, 基线表达, go_n) → ρ̂
  NCP-prior   分数 = e / σ(ρ̃_prior, 模型侧, 先验, 设计特征)    ρ̃_prior 另加 go_rho、go_eff、emb_rho
  NCP-xline   再加跨细胞系先验（其他筛选中同一基因的实测信度、效应、细胞数；来源见 c3_data.XLINE_SOURCES）
  NCP-nocell  NCP-xline 去掉 K562 细胞数（必需基因筛选中细胞数部分反映适应度效应，不是纯设计量）
  CQR-xline   一侧共形分位数回归（Romano 2019）：q̂ = GBM 0.9 分位数（同 NCP-xline 的特征），分数 = e − q̂
  Mondrian    NCP-xline 分数，按 ρ̃_xline 三档分别校准
  RobΓ-xline  NCP-xline 分数，Γ-稳健分位数（Jin, Ren & Candès 2023 的边际敏感性模型：测试分布相对校准分布的
              似然比在 [1/Γ, Γ] 内未知时的最坏情形；Γ = 2、3）。用于测量前看不到的质量移位
  WCP-xline   NCP-xline 分数 + 似然比权重（逻辑回归区分 P 与 T1，按 99% 分位截断；RPE1 缺失值用 P 的中位数填）
参照（回顾：用测试扰动自己的实测 ρ̂，部署时拿不到，只作为"信度信息最多能带来多少"的上限）
  Oracle-Mond NCP-model 分数，按实测 ρ̂ 三档分别校准
  Oracle-CQR  CQR，特征 = 实测 ρ̂ + 模型侧
评估：边际覆盖、按实测 ρ̂ 三档（全体固定档界）的覆盖、上界中位、有信息的比例（上界 < 0.8，即保证 r > 0.2）、
      AUGRC（用 −上界作为置信度对 e 排序）
运行：.venv/bin/python -I -B code/analysis/c3_bounds.py [linear|mean] [重复次数] [数据集，默认 k562] [移位列表，逗号分隔] [误差定义 r|rc|mse，默认 r] [每次划分结果 CSV 路径，可选]
"""
import pathlib
import sys
import warnings

import numpy as np
import pandas as pd
from scipy.stats import beta
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold, KFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import c3_data as cd  # noqa: E402
import k562_phase3_minimal as p3  # noqa: E402
import pertceil as pc  # noqa: E402

warnings.filterwarnings("ignore")
ALPHA, N_B, N_T, N_P_TILT = 0.1, 500, 400, 600
MODEL_F = ["nn", "norm", "emb"]
DESIGN_F = ["log_cells", "basal", "go_n"]
PRIOR_F = DESIGN_F + ["go_rho", "go_eff", "emb_rho"]
ROB_GAMMAS = (2, 3)
PROSPECTIVE = ["SCP", "NCP-model", "NCP-design", "NCP-prior", "NCP-xline", "NCP-nocell", "CQR-xline", "Mondrian",
               "WCP-xline", *[f"Rob{g}-xline" for g in ROB_GAMMAS]]
ORACLE = ["Oracle-Mond", "Oracle-CQR"]
# 附加方法（误差为 MSE 等随效应大小增长时用）：NCP-xline 分数按“测量前预测的效应大小”三档分别校准
EXTRA = ["Mondrian-eff", "CQR-model", "Mond-cells", "CQR-nocell", "Mondrian-nocell", "WCP-nocell", "WCP-nocell-nocap",
         *[f"Rob{g}-nocell" for g in ROB_GAMMAS], "Mond-prior", "Rob2-prior", "Mond-scale", "Mond-scale-prior"]
# *-prior（v3 主方法）：NCP-nocell 分数，按先验可得性分层校准（全部先验来源都测过该基因 vs 不是）。
# 先验丰富的扰动尺度偏小，合并分位数对它们欠覆盖（K562 全基因组伪前瞻检验：0.785；X-Atlas 全基因组 0.74–0.78）。
# 某层校准扰动少于 MIN_STRATUM 时该层用合并分位数。
MIN_STRATUM = 20
# *-nocell：与 *-xline 相同的构造，但先验不含目标筛选自己的细胞数（严格前瞻；审稿意见 R1-M4 / R2-M8 / R3-M1）
# 通用保形基线（与 ConfPert / Gallone 2026 所用方法对应）：CQR-model = 只用模型侧特征的分位数回归保形；
# Mond-cells = 按可观测子组（细胞数三档）分别校准的普通分数（ConfPert 的"子组条件"头）
REPS_CSV = None  # 设为路径时，report 把每次划分的结果追加写入（用于按划分的置信区间）


def gbm(**kw):
    return HistGradientBoostingRegressor(max_depth=3, max_iter=200, learning_rate=0.05, random_state=0, **kw)


def scp_q(s):
    k = int(np.ceil((len(s) + 1) * (1 - ALPHA)))
    return np.inf if k > len(s) else float(np.sort(s)[k - 1])


def robust_q(s, gamma):
    """Γ-稳健分位数：对手把权重 Γ 放在大于 q 的校准分数和测试点上、权重 1 放在其余点上时，
    仍满足 k / (k + Γ(n − k + 1)) ≥ 1 − α 的最小第 k 个分数（Γ = 1 时等于 scp_q）。"""
    n = len(s)
    k = np.arange(1, n + 1)
    ok = k / (k + gamma * (n - k + 1)) >= 1 - ALPHA
    return float(np.sort(s)[k[ok][0] - 1]) if ok.any() else np.inf


def crossfit_on_P(X, y, P, others, groups=None, **kw):
    """在 P 上拟合；P 自身用 5 折交叉拟合（避免过拟合值传给下游），others 用全部 P 的模型。
    groups：P 中同一基因的多个副本（深度扩增）放在同一折。"""
    out = np.full(len(X), np.nan)
    out[others] = gbm(**kw).fit(X[P], y[P]).predict(X[others])
    cv = KFold(5, shuffle=True, random_state=0).split(P) if groups is None else GroupKFold(5).split(P, groups=groups[P])
    for tr, te in cv:
        out[P[te]] = gbm(**kw).fit(X[P[tr]], y[P[tr]]).predict(X[P[te]])
    return out


def split(rng, df, kind, fam=None):
    idx = np.arange(len(df))
    if kind in ("random", "family", "half_depth"):
        T = fam if kind == "family" else rng.choice(idx, N_T, replace=False)
        B = rng.choice(np.setdiff1d(idx, T), N_B, replace=False)
        return np.setdiff1d(idx, np.r_[T, B]), B, T
    lam = float(kind.split(":")[1]) if ":" in kind else 1.2
    z = (df.rho if kind.startswith("tilt_rho") else df.go_n).to_numpy()
    z = (z - z.mean()) / z.std()

    def tilt(pool, w, n):
        return rng.choice(pool, n, replace=False, p=w[pool] / w[pool].sum())
    T = tilt(idx, np.exp(-lam * z), N_T)
    BP = tilt(np.setdiff1d(idx, T), np.exp(lam / 2 * z), N_B + N_P_TILT)
    return BP[N_B:], BP[:N_B], T


def xline_f(xcols):
    """先验特征（含跨细胞系）与去掉本数据集细胞数的版本。"""
    xl = PRIOR_F + list(xcols)
    return xl, [c for c in xl if c != "log_cells"]


def prior_strata(F, xcols) -> np.ndarray:
    """先验分层：True = 全部跨细胞系信度先验来源都测过该基因（测量前已知）。"""
    xr = [c for c in xcols if c.startswith("x_rho_")]
    return np.isfinite(np.column_stack([F[c] for c in xr])).all(1) if xr else np.zeros(len(F["e"]), bool)


def strat_q(scores_B, st_B, st_T, q=None):
    """每层一个保形分位数（q：分位数函数，默认 scp_q）；层内校准扰动不足时用合并分位数。"""
    q = q or scp_q
    pooled = q(scores_B)
    qs = {k: q(scores_B[st_B == k]) if (st_B == k).sum() >= MIN_STRATUM else pooled for k in (False, True)}
    return np.array([qs[k] for k in st_T])


def strat_q_multi(scores_B, st_B, st_T, q=None):
    """多层版本：每层一个分位数，层内校准扰动不足 MIN_STRATUM 时用合并分位数。"""
    q = q or scp_q
    pooled = q(scores_B)
    qs = {k: q(scores_B[st_B == k]) if (st_B == k).sum() >= MIN_STRATUM else pooled for k in np.unique(st_T)}
    return np.array([qs[k] for k in st_T])


def bounds(F, P, B, T, perm, xcols, groups=None):
    """返回 {方法: T 上的上界} 与 WCP 的 ESS。F：特征表（numpy 列字典）；perm：T 的随机排列（前半 T1 拟合权重）。"""
    e = F["e"]
    others = np.r_[B, T]
    X = lambda cols: np.column_stack([F[c] for c in cols])  # noqa: E731
    cf = lambda Xm, y, **kw: crossfit_on_P(Xm, y, P, others, groups, **kw)  # noqa: E731
    xline_cols, nocell_cols = xline_f(xcols)
    F["rho_t_design"] = cf(X(DESIGN_F), F["rho"])
    F["rho_t_prior"] = cf(X(PRIOR_F), F["rho"])
    F["rho_t_xline"] = cf(X(xline_cols), F["rho"])
    F["rho_t_nocell"] = cf(X(nocell_cols), F["rho"])
    sets = {"NCP-model": MODEL_F, "NCP-design": ["rho_t_design"] + MODEL_F + ["go_n"],
            "NCP-prior": ["rho_t_prior"] + MODEL_F + PRIOR_F, "NCP-xline": ["rho_t_xline"] + MODEL_F + xline_cols,
            "NCP-nocell": ["rho_t_nocell"] + MODEL_F + nocell_cols}
    ups, sc = {"SCP": np.full(len(T), scp_q(e[B]))}, {}
    for k, cols in sets.items():
        s = np.exp(cf(X(cols), np.log(e + 1e-6)))
        sc[k] = s
        ups[k] = s[T] * scp_q(e[B] / s[B])
    for g in ROB_GAMMAS:
        for pk in ("xline", "nocell"):
            s = sc[f"NCP-{pk}"]
            ups[f"Rob{g}-{pk}"] = s[T] * robust_q(e[B] / s[B], g)
    q = cf(X(sets["NCP-nocell"]), e, loss="quantile", quantile=1 - ALPHA)
    ups["CQR-nocell"] = q[T] + scp_q(e[B] - q[B])
    s = sc["NCP-nocell"]
    st = prior_strata(F, xcols)
    ups["Mond-prior"] = s[T] * strat_q(e[B] / s[B], st[B], st[T])
    ups["Rob2-prior"] = s[T] * strat_q(e[B] / s[B], st[B], st[T], lambda x: robust_q(x, 2))
    # Mond-scale：同一分数按尺度 s(x) 三档（档界取 P）分别校准。有信息的上界集中在 s 最小的一档，分档后该档内
    # 有有限样本保证（第二轮审稿 R1-M3）。Mond-scale-prior：再与先验分层交叉
    edges_s = np.quantile(s[P], [1 / 3, 2 / 3])
    bBs, bTs = np.digitize(s[B], edges_s), np.digitize(s[T], edges_s)
    ups["Mond-scale"] = s[T] * strat_q_multi(e[B] / s[B], bBs, bTs)
    ups["Mond-scale-prior"] = s[T] * strat_q_multi(e[B] / s[B], bBs * 2 + st[B], bTs * 2 + st[T])
    edges = np.quantile(F["rho_t_nocell"][P], [1 / 3, 2 / 3])
    bB, bT = np.digitize(F["rho_t_nocell"][B], edges), np.digitize(F["rho_t_nocell"][T], edges)
    qm = {b: scp_q((e[B] / s[B])[bB == b]) for b in range(3)}
    ups["Mondrian-nocell"] = s[T] * np.array([qm[b] for b in bT])
    q = cf(X(sets["NCP-xline"]), e, loss="quantile", quantile=1 - ALPHA)
    ups["CQR-xline"] = q[T] + scp_q(e[B] - q[B])
    s = sc["NCP-xline"]
    edges = np.quantile(F["rho_t_xline"][P], [1 / 3, 2 / 3])
    bB, bT = np.digitize(F["rho_t_xline"][B], edges), np.digitize(F["rho_t_xline"][T], edges)
    qm = {b: scp_q((e[B] / s[B])[bB == b]) for b in range(3)}
    ups["Mondrian"] = s[T] * np.array([qm[b] for b in bT])
    eff_t = cf(X(xline_cols), F["log_eff"])  # 只用 P 的实测效应训练；B、T 用预测值
    edges = np.quantile(eff_t[P], [1 / 3, 2 / 3])
    bB, bT = np.digitize(eff_t[B], edges), np.digitize(eff_t[T], edges)
    qm = {b: scp_q((e[B] / s[B])[bB == b]) for b in range(3)}
    ups["Mondrian-eff"] = s[T] * np.array([qm[b] for b in bT])
    q = cf(X(MODEL_F), e, loss="quantile", quantile=1 - ALPHA)
    ups["CQR-model"] = q[T] + scp_q(e[B] - q[B])
    edges = np.quantile(F["log_cells"][P], [1 / 3, 2 / 3])
    bB, bT = np.digitize(F["log_cells"][B], edges), np.digitize(F["log_cells"][T], edges)
    qm = {b: scp_q(e[B][bB == b]) for b in range(3)}
    ups["Mond-cells"] = np.array([qm[b] for b in bT])
    T1 = perm[: len(T) // 2]
    Xw = X(sets["NCP-xline"])
    Xw = np.where(np.isnan(Xw), np.nanmedian(Xw[P], axis=0), Xw)
    clf = make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=2000))
    clf.fit(np.vstack([Xw[P], Xw[T][T1]]), np.r_[np.zeros(len(P)), np.ones(len(T1))])
    def w(rows):  # 倾斜划分时有靶基因不在 P ∪ B ∪ T 中（特征为 NaN），只对 B、T 计算
        pr = np.clip(clf.predict_proba(Xw[rows])[:, 1], 1e-4, 1 - 1e-4)
        return pr / (1 - pr) * len(P) / len(T1)
    wB, wT = w(B), w(T)
    s2 = sc["NCP-nocell"]
    ups["WCP-nocell-nocap"] = pc.weighted_conformal_upper(e[B] / s2[B], wB, wT, s2[T], alpha=ALPHA)  # 不截断权重（R1-M5）
    cap = np.quantile(np.r_[wB, wT], 0.99)
    wB, wT = np.minimum(wB, cap), np.minimum(wT, cap)
    ups["WCP-xline"] = pc.weighted_conformal_upper(e[B] / s[B], wB, wT, s[T], alpha=ALPHA)
    s2 = sc["NCP-nocell"]
    ups["WCP-nocell"] = pc.weighted_conformal_upper(e[B] / s2[B], wB, wT, s2[T], alpha=ALPHA)
    # 回顾参照：实测 ρ̂
    s = sc["NCP-model"]
    edges = np.quantile(F["rho"][P], [1 / 3, 2 / 3])
    bB, bT = np.digitize(F["rho"][B], edges), np.digitize(F["rho"][T], edges)
    qm = {b: scp_q((e[B] / s[B])[bB == b]) for b in range(3)}
    ups["Oracle-Mond"] = s[T] * np.array([qm[b] for b in bT])
    q = cf(X(["rho"] + MODEL_F), e, loss="quantile", quantile=1 - ALPHA)
    ups["Oracle-CQR"] = q[T] + scp_q(e[B] - q[B])
    return ups, wB.sum() ** 2 / (wB ** 2).sum()


DM_KEEP = ["SCP", "NCP-xline", "NCP-nocell", "WCP-xline", "WCP-nocell", "Mond-prior", "Oracle-Mond"]


def depth_matched(F, d, P, B, T, perm):
    """half_depth 下的深度匹配校准。返回 {DM-* / DMA-*: T 上的上界}。"""
    half = {"e": F["e_half"], "log_cells": d.df.log_cells_half.to_numpy(), "rho": d.df.rho_half.to_numpy()}
    G = {k: v.copy() for k, v in F.items()}
    for k, v in half.items():  # DM：B 改为半深度（T 本来就是半深度）
        G[k][B] = v[B]
    ups, _ = bounds(G, P, B, T, perm, d.xcols)
    out = {f"DM-{k}": ups[k] for k in DM_KEEP}
    n = len(F["e"])  # DMA：下标 n.. 为每个靶基因的半深度副本；P 用两份，B、T 用半深度副本
    H = {k: np.r_[v, half[k] if k in half else v] for k, v in F.items() if not k.startswith("rho_t_")}
    groups = np.r_[np.arange(n), np.arange(n)]
    ups, _ = bounds(H, np.r_[P, P + n], B + n, T + n, perm, d.xcols, groups)
    out.update({f"DMA-{k}": ups[k] for k in DM_KEEP})
    return out


def run_one(rng, d, model, kind, fam=None, seed=0, metric="r"):
    P, B, T = split(rng, d.df, kind, fam)
    half = np.r_[np.zeros(len(B), bool), np.full(len(T), kind == "half_depth")]
    mf = cd.model_features(d, P, np.r_[B, T], model, seed, half, metric)
    F = {c: d.df[c].to_numpy(dtype=float, copy=True) for c in ["rho", "log_cells", "basal", "go_n", "log_eff", *d.xcols]}
    if kind == "half_depth":  # 测试扰动的测量只有一半细胞：细胞数与实测信度按半深度
        F["log_cells"][T] = d.df.log_cells_half.to_numpy()[T]
        F["rho"][T] = d.df.rho_half.to_numpy()[T]
    F.update({c: mf[c].to_numpy(dtype=float) for c in mf.columns})
    perm = rng.permutation(len(T))
    T2 = perm[len(T) // 2:]
    ups, ess = bounds(F, P, B, T, perm, d.xcols)
    if kind == "half_depth":
        ups.update(depth_matched(F, d, P, B, T, perm))
    ev = T[T2]
    e = F["e"][ev]
    rb = np.digitize(F["rho"][ev], np.quantile(d.df.rho, [1 / 3, 2 / 3]))
    pst = prior_strata(F, d.xcols)[ev]
    res = {}
    for k, u in ups.items():
        u = u[T2]
        cov = e <= u
        fin = np.isfinite(u)
        res[k] = dict(n_cov=cov.sum(), n=len(cov), cov=cov.mean(),
                      **{f"cov_t{b}": cov[rb == b].mean() if (rb == b).any() else np.nan for b in range(3)},
                      width=np.median(u[fin]) if fin.any() else np.inf, inf=1 - fin.mean(),
                      info=np.mean(u < 0.8), augrc=p3.augrc(-np.where(fin, u, 1e9), e),
                      cov_p1=cov[pst].mean() if pst.any() else np.nan, cov_p0=cov[~pst].mean() if (~pst).any() else np.nan)
    diag = {k: np.corrcoef(F[f"rho_t_{k}"][T], F["rho"][T])[0, 1] for k in ["design", "prior", "xline", "nocell"]}
    return res, dict(ess=ess, **diag)


def report(kind, out):
    res, diag = [o[0] for o in out], [o[1] for o in out]
    rr = "，".join(f"{k} {np.median([x[k] for x in diag]):.2f}" for k in ["design", "prior", "xline", "nocell"])
    print(f"\n### 移位 = {kind}（{len(res)} 次；测试集上 r(ρ̃, ρ̂)：{rr}；WCP ESS 中位 {np.median([x['ess'] for x in diag]):.0f}/{N_B}）")
    print(f"{'方法':<12}{'边际覆盖':>8}{'合并 [95% CI]':>20}{'低ρ̂档':>8}{'中ρ̂档':>8}{'高ρ̂档':>8}{'上界中位':>8}{'有信息':>8}{'∞':>6}{'AUGRC':>8}{'低档SE':>8}{'AUGRC SE':>8}{'全先验':>8}{'缺先验':>8}")
    if REPS_CSV is not None:
        pd.DataFrame([dict(kind=kind, rep=i, method=k, **{m: r[k][m] for m in ("cov", "cov_t0", "cov_t1", "cov_t2", "info", "augrc", "cov_p1", "cov_p0")})
                      for i, r in enumerate(res) for k in r]).to_csv(REPS_CSV, mode="a", index=False,
                                                                    header=not pathlib.Path(REPS_CSV).exists())
    for k in PROSPECTIVE + [k for k in EXTRA if k in res[0]] + ORACLE + [k for k in res[0] if k.startswith("DM")]:
        v = {m: np.array([r[k][m] for r in res], float) for m in res[0][k]}
        x, n = v["n_cov"].sum(), v["n"].sum()
        lo, hi = beta.ppf(0.025, x, n - x + 1), beta.ppf(0.975, x + 1, n - x)
        print(f"{k:<12}{v['cov'].mean():>8.3f}{x / n:>8.3f} [{lo:.3f},{hi:.3f}]"
              + "".join(f"{np.nanmean(v[f'cov_t{b}']):>8.3f}" for b in range(3))
              + f"{np.median(v['width']):>8.3f}{v['info'].mean():>8.2f}{v['inf'].mean():>6.2f}{v['augrc'].mean():>8.3f}"
              + f"{np.nanstd(v['cov_t0'], ddof=1) / np.sqrt(len(res)):>8.3f}{np.std(v['augrc'], ddof=1) / np.sqrt(len(res)):>8.4f}"
              + f"{np.nanmean(v['cov_p1']):>8.3f}{np.nanmean(v['cov_p0']):>8.3f}")
        if k == PROSPECTIVE[-1]:
            print("  ---- 回顾参照（用测试扰动自己的实测 ρ̂）----")
        if k == ORACLE[-1] and "DM-SCP" in res[0]:
            print("  ---- 深度匹配校准（DM：B 半深度；DMA：再加 P 的半深度副本）----")


def pick_families(go, n_fam=20, lo=40, hi=150, seed=0):
    members = {}
    for i, terms in enumerate(go):
        for t in terms:
            members.setdefault(t, []).append(i)
    cand = sorted((t, np.array(v)) for t, v in members.items() if lo <= len(v) <= hi)  # 排序：保证可复现
    out = []
    for j in np.random.default_rng(seed).permutation(len(cand)):
        t, v = cand[j]
        if all(len(np.intersect1d(v, u)) / len(np.union1d(v, u)) < 0.2 for _, u in out):
            out.append((t, v))
        if len(out) == n_fam:
            break
    return out


def main(model="linear", reps=30, dataset="k562", kinds="random,half_depth,tilt_rho,tilt_study,family", metric="r",
         reps_csv=None):
    global REPS_CSV
    REPS_CSV = reps_csv
    d = cd.load(dataset)
    print(f"数据集 {dataset}（跨细胞系先验：{', '.join(cd.parse(dataset)[1])}）；"
          f"模型 {model}（每次划分在 P 上重新训练）：{len(d.df)} 个靶基因；α = {ALPHA}；有信息 = 上界 < 0.8（保证 r > 0.2）"
          + ("" if metric == "r" else f"；误差定义 = {metric}（{'1 − r_c' if metric == 'rc' else '均方误差'}；"
             + ("有信息 = 保证 r_c > 0.2）" if metric == "rc" else "“有信息”列无意义）")))
    rng = np.random.default_rng(20261124)
    kinds = kinds.split(",")
    for kind in [k for k in kinds if k != "family"]:
        report(kind, [run_one(rng, d, model, kind, seed=i, metric=metric) for i in range(reps)])
    if "family" not in kinds:
        return
    fams = pick_families(d.go)
    print(f"\n留出家族 {len(fams)} 个：" + " ".join(f"{t}({len(v)})" for t, v in fams))
    report("family", [run_one(rng, d, model, "family", v, seed=i, metric=metric) for i, (_, v) in enumerate(fams)])


if __name__ == "__main__":
    main(*([sys.argv[1]] if len(sys.argv) > 1 else []), *([int(sys.argv[2])] if len(sys.argv) > 2 else []),
         *([sys.argv[3]] if len(sys.argv) > 3 else []), *([sys.argv[4]] if len(sys.argv) > 4 else []),
         *([sys.argv[5]] if len(sys.argv) > 5 else []), *([sys.argv[6]] if len(sys.argv) > 6 else []))
