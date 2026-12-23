"""
pertceil.py —— 路线一核心函数库

功能：
  1. 扰动效应的信度：随机对半（共享/独立对照）、按 sgRNA 分组、按相同组大小随机分组
  2. 天花板与 ceiling efficiency（eta = r / sqrt(rho)）
  3. 全局 / 特异分量分解
  4. 局部自适应分裂保形、协变量移位下的加权保形
  5. 选择性预测（风险-覆盖曲线、AURC）
  6. 带克隆结构的合成筛选数据（用于验证以上函数）

约定：
  * 表达矩阵为 log-normalized 的 dense numpy 数组 (cells x genes)；稀疏矩阵先用 to_dense 转换
  * delta = 扰动细胞均值 - 对照细胞均值（log 空间）
  * 所有随机过程都显式接收 seed，保证可复现

状态：仅在合成数据上测试（见 test_synthetic.py），尚未在真实数据上验证。
"""
from __future__ import annotations

import numpy as np


# ============================================================
# 基础工具
# ============================================================

def to_dense(X) -> np.ndarray:
    """稀疏矩阵（scipy.sparse / anndata 视图）转 dense；不强制依赖 scipy。"""
    if hasattr(X, "toarray"):
        return np.asarray(X.toarray(), dtype=float)
    return np.asarray(X, dtype=float)


def pearson(a, b) -> float:
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    a = a - a.mean()
    b = b - b.mean()
    den = np.sqrt((a @ a) * (b @ b))
    return float(a @ b / den) if den > 0 else np.nan


def cosine(a, b) -> float:
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    den = np.linalg.norm(a) * np.linalg.norm(b)
    return float(a @ b / den) if den > 0 else np.nan


def spearman_brown(r: float, k: float = 2) -> float:
    """把"单份数据之间的相关 r"外推为"k 份合并后的信度"。
    r <= 0 时直接返回 r（表示没有可复现信号），避免公式在负值区发散。"""
    if r is None or np.isnan(r):
        return np.nan
    if r <= 0:
        return float(r)
    return float(k * r / (1.0 + (k - 1.0) * r))


def ceiling_from_reliability(rho: float) -> float:
    """相关类指标的理论上限 = sqrt(信度)；信度 <= 0 记为 0。"""
    if rho is None or np.isnan(rho):
        return np.nan
    return float(np.sqrt(max(rho, 0.0)))


def ceiling_efficiency(r_model: float, rho: float, min_rho: float = 0.5) -> float:
    """eta = r / sqrt(rho)。rho < min_rho 的扰动视为噪声主导，返回 nan，不参与汇总。"""
    if rho is None or np.isnan(rho) or rho < min_rho:
        return np.nan
    return float(r_model / np.sqrt(rho))


def _post(d, transform, gene_idx):
    """先做变换（如去掉全局分量，作用在完整基因空间），再取基因子集（如排除靶基因）。"""
    if transform is not None:
        d = transform(d)
    if gene_idx is not None:
        d = d[gene_idx]
    return d


# ============================================================
# 信度估计
# ============================================================

def split_half_reliability(Xp, Xc, n_rep=100, split_control=True,
                           gene_idx=None, transform=None, seed=0):
    """随机对半划分的信度。
    split_control=False：两半共用同一个对照均值（文献常见做法，含"共享对照"膨胀）
    split_control=True ：对照细胞也随机对半，两半各用独立的对照
    返回 (Spearman-Brown 校正后的信度, 半样本相关中位数)"""
    rng = np.random.default_rng(seed)
    n_p, n_c = Xp.shape[0], Xc.shape[0]
    if n_p < 4 or n_c < 4:
        return np.nan, np.nan
    mu_c = Xc.mean(axis=0)
    rs = np.empty(n_rep)
    for t in range(n_rep):
        ip = rng.permutation(n_p)
        h = n_p // 2
        m1, m2 = Xp[ip[:h]].mean(axis=0), Xp[ip[h:2 * h]].mean(axis=0)
        if split_control:
            ic = rng.permutation(n_c)
            hc = n_c // 2
            c1, c2 = Xc[ic[:hc]].mean(axis=0), Xc[ic[hc:2 * hc]].mean(axis=0)
        else:
            c1 = c2 = mu_c
        rs[t] = pearson(_post(m1 - c1, transform, gene_idx),
                        _post(m2 - c2, transform, gene_idx))
    r_half = float(np.nanmedian(rs))
    return spearman_brown(r_half, 2), r_half


def partition_reliability(groups, Xc, split_control=True, gene_idx=None,
                          transform=None, min_cells=10, seed=0):
    """给定细胞分组（例如每条 sgRNA 一组），组间 delta 两两相关取中位数，
    再按组数 k 做 Spearman-Brown 外推到合并数据。
    split_control=True 时对照被随机分成 k 份，每组用独立的一份，消除共享对照膨胀。
    返回 (信度, 组间相关中位数, 有效组数 k)"""
    rng = np.random.default_rng(seed)
    groups = [g for g in groups if g.shape[0] >= min_cells]
    k = len(groups)
    if k < 2:
        return np.nan, np.nan, k
    ic = rng.permutation(Xc.shape[0])
    parts = np.array_split(ic, k) if split_control else [ic] * k
    deltas = [_post(Xg.mean(axis=0) - Xc[p].mean(axis=0), transform, gene_idx)
              for Xg, p in zip(groups, parts)]
    rs = [pearson(deltas[i], deltas[j]) for i in range(k) for j in range(i + 1, k)]
    r_pair = float(np.nanmedian(rs))
    return spearman_brown(r_pair, k), r_pair, k


def guide_reliability(X_by_guide: dict, Xc, n_ctrl_rep=10, seed=0, **kw):
    """按真实 sgRNA 分组的信度（不同 sgRNA 来自独立转导事件，不共享克隆）。
    对照的随机划分重复 n_ctrl_rep 次取中位数，减小对照划分带来的随机性。"""
    groups = list(X_by_guide.values())
    res = [partition_reliability(groups, Xc, seed=seed + i, **kw) for i in range(n_ctrl_rep)]
    return (float(np.nanmedian([r[0] for r in res])),
            float(np.nanmedian([r[1] for r in res])),
            res[0][2])


def matched_random_reliability(X_by_guide: dict, Xc, n_rep=50, seed=0, **kw):
    """对照实验：把同一靶基因的全部细胞打乱，按与真实 sgRNA 相同的组大小重新分组。
    与 guide_reliability 相比，只改变"是否按 sgRNA 分组"这一个因素。"""
    rng = np.random.default_rng(seed)
    mats = list(X_by_guide.values())
    sizes = [m.shape[0] for m in mats]
    Xall = np.vstack(mats)
    cuts = np.cumsum(sizes)[:-1]
    out = []
    for t in range(n_rep):
        idx = rng.permutation(Xall.shape[0])
        groups = [Xall[s] for s in np.split(idx, cuts)]
        out.append(partition_reliability(groups, Xc, seed=seed + 1000 + t, **kw))
    return (float(np.nanmedian([o[0] for o in out])),
            float(np.nanmedian([o[1] for o in out])),
            out[0][2])


# ============================================================
# 全局 / 特异分量
# ============================================================

def global_directions(D, k=1, exclude=None):
    """D: (扰动数, 基因数) 的 delta 矩阵。不去中心——全局响应正是各扰动共有的偏移。
    返回前 k 个右奇异向量 (k, 基因数)，符号固定为与平均 delta 同向。
    exclude: 估计时排除的行（留一估计，避免用被评估的扰动自己定义方向）。"""
    M = D if exclude is None else np.delete(D, exclude, axis=0)
    _, _, Vt = np.linalg.svd(M, full_matrices=False)
    V = Vt[:k].copy()
    s = np.sign(V @ M.mean(axis=0))
    s[s == 0] = 1
    return V * s[:, None]


def remove_global(V):
    """返回一个函数：去掉 delta 在全局子空间上的投影，得到特异分量。"""
    def f(d):
        return d - (V @ d) @ V
    return f


def global_coef(d, V):
    """delta 在全局子空间上的系数 (k,)。"""
    return V @ d


# ============================================================
# 保形校准
# ============================================================

class NormalizedConformal:
    """误差上界的局部自适应分裂保形预测。
    关键：fit_scale 与 calibrate 必须使用互不重叠的扰动集合，且两者都不能参与基础模型训练，
    否则有限样本覆盖保证失效。"""

    def __init__(self, alpha=0.1, scale_model=None, eps=1e-6):
        self.alpha = alpha
        self.eps = eps
        if scale_model is None:
            # 默认用支持缺失值的梯度提升树；只在需要时导入 sklearn
            from sklearn.ensemble import HistGradientBoostingRegressor
            scale_model = HistGradientBoostingRegressor(max_depth=3, max_iter=200,
                                                        learning_rate=0.05, random_state=0)
        self.scale_model = scale_model

    def fit_scale(self, F_a, err_a):
        self.scale_model.fit(F_a, np.log(np.asarray(err_a, float) + self.eps))
        return self

    def scale(self, F):
        return np.clip(np.exp(self.scale_model.predict(F)), self.eps, None)

    def calibrate(self, F_b, err_b):
        self.scores_ = np.asarray(err_b, float) / self.scale(F_b)
        n = len(self.scores_)
        k = int(np.ceil((n + 1) * (1 - self.alpha)))
        self.q_ = np.inf if k > n else float(np.sort(self.scores_)[k - 1])
        return self

    def upper(self, F):
        return self.scale(F) * self.q_


def covariate_shift_weights(F_cal, F_test, C=1.0):
    """用逻辑回归区分校准集与测试集，估计似然比 w(x) = p_test(x) / p_cal(x)。
    缺失值用中位数填补。"""
    from sklearn.impute import SimpleImputer
    from sklearn.linear_model import LogisticRegression
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    F_cal = np.asarray(F_cal, float)
    F_test = np.asarray(F_test, float)
    X = np.vstack([F_cal, F_test])
    y = np.r_[np.zeros(len(F_cal)), np.ones(len(F_test))]
    clf = make_pipeline(SimpleImputer(strategy="median"), StandardScaler(),
                        LogisticRegression(C=C, max_iter=2000))
    clf.fit(X, y)
    p = np.clip(clf.predict_proba(X)[:, 1], 1e-4, 1 - 1e-4)
    w = p / (1 - p) * (len(F_cal) / len(F_test))
    return w[:len(F_cal)], w[len(F_cal):]


def weighted_conformal_upper(scores_cal, w_cal, w_test, scale_test, alpha=0.1):
    """协变量移位下的加权分裂保形（Tibshirani et al., NeurIPS 2019）。
    每个测试点有自己的加权分位数；权重质量不足时返回 inf（即应当弃答）。"""
    order = np.argsort(scores_cal)
    s = np.asarray(scores_cal, float)[order]
    cw = np.cumsum(np.asarray(w_cal, float)[order])
    ups = np.empty(len(w_test))
    for j, wt in enumerate(w_test):
        cum = cw / (cw[-1] + wt)
        idx = int(np.searchsorted(cum, 1 - alpha))
        ups[j] = scale_test[j] * (s[idx] if idx < len(s) else np.inf)
    return ups


# ============================================================
# 选择性预测
# ============================================================

def risk_coverage(conf, err):
    """conf 越大越可信。返回 (覆盖率, 累计风险, AURC, E-AURC)。
    E-AURC = AURC - 理想排序（按真实误差排序）的 AURC。"""
    conf = np.asarray(conf, float)
    err = np.asarray(err, float)
    order = np.argsort(-conf, kind="stable")
    e = err[order]
    i = np.arange(1, len(e) + 1)
    risk = np.cumsum(e) / i
    aurc = float(risk.mean())
    aurc_oracle = float((np.cumsum(np.sort(err)) / i).mean())
    return i / len(e), risk, aurc, aurc - aurc_oracle


# ============================================================
# 合成数据（用于验证）
# ============================================================

def simulate_screen(n_genes=400, n_targets=60, guides_per_target=3, cells_per_guide=80,
                    clones_per_guide=5, clone_sd=0.35, spec_sd=0.6, spec_frac=0.1,
                    global_scale=0.25, frac_null=0.3, noise_sd=1.0, n_ctrl=400, seed=0):
    """合成混池 CRISPR 筛选。
    每条 sgRNA 的细胞来自少数几个克隆，克隆带可遗传的表达偏移（模拟低 MOI 转导后扩增）。
    零效应靶基因（模拟不表达的靶基因）真实效应为 0。
    真实效应 = 全局分量（共享方向 x 扰动特异强度）+ 稀疏特异分量。"""
    rng = np.random.default_rng(seed)
    base = rng.normal(0, 1, n_genes)
    gdir = rng.normal(0, 1, n_genes)
    gdir /= np.linalg.norm(gdir)
    Xc = base + rng.normal(0, noise_sd, (n_ctrl, n_genes))
    X_by_target, true_effect, is_null = {}, {}, {}
    for t in range(n_targets):
        name = f"T{t:03d}"
        null = bool(rng.random() < frac_null)
        if null:
            eff = np.zeros(n_genes)
        else:
            mask = rng.random(n_genes) < spec_frac
            spec = np.where(mask, rng.normal(0, spec_sd, n_genes), 0.0)
            a = rng.gamma(2.0, 0.2)
            eff = a * global_scale * np.sqrt(n_genes) * gdir + spec
        guides = {}
        for g in range(guides_per_target):
            offs = rng.normal(0, clone_sd, (clones_per_guide, n_genes))
            p = rng.dirichlet(np.full(clones_per_guide, 0.8))
            cid = rng.choice(clones_per_guide, size=cells_per_guide, p=p)
            guides[f"{name}_g{g}"] = (base + eff + offs[cid]
                                      + rng.normal(0, noise_sd, (cells_per_guide, n_genes)))
        X_by_target[name], true_effect[name], is_null[name] = guides, eff, null
    return {"Xc": Xc, "X_by_target": X_by_target, "true_effect": true_effect,
            "is_null": is_null, "global_dir": gdir}
