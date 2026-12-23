"""
sim_reliability_estimators.py —— 阶段 1 · S1：逐扰动信度估计量的模拟比较（PLAN_v2 第 3 节）

问题：哪种估计量在 guide 效力不等、细胞数不等、克隆结构、脱靶、低细胞数等情形下最接近真实信度？
不修改 code/pertceil.py，只调用其中的 split_half_reliability / guide_reliability / pearson / spearman_brown。

估计目标（estimand）
  rho_true   = corr^2(合并 delta 的观测值, 合并 delta 的期望值)，期望值 = 各 guide 真实效应按细胞数加权
               （包含 guide 特异的脱靶效应；克隆偏移、细胞噪声、对照噪声都算噪声）
  rho_shared = corr^2(观测值, 靶向效应 eff_on)：只把"靶基因身份决定的效应"当信号（脱靶情形下才不同）
  rho_redo   = corr(两次完全独立实验的合并 delta)：新细胞、新克隆、新对照、同一组 guide。
               用来核对 rho_true 的定义（经典测量模型下两者期望相等）

估计量
  RH-SB     随机对半 + Spearman-Brown，对照按细胞独立对半（= Wang 等 2026 的做法）
  G-SB      sgRNA 分组 + Spearman-Brown，对照按细胞拆 k 份（= Huang 2026 的思路，pertceil.guide_reliability）
  Kristof   三部分同质（congeneric）信度（Kristof 1974），对照按细胞数比例拆分；只用于 3 条 guide
  A-naive   免拆分解析信度：rho = 1 - mean_g(v_g) / Var_g(delta)，v_g = sum_k p_k^2 s2_kg/n_k + s2_cg/N_c
  A-clust   同上，但方差用聚类稳健估计：扰动细胞按克隆聚类（需要克隆标签），对照按对照 guide 聚类
  A-anova   同上，但克隆方差用单因素随机效应 ANOVA 估计（Huang 2026 估计 ICC 的同一方法；需要克隆标签）
  A-cdh     同上，扰动侧的均值方差只用"克隆不相交两半"之差估计（模拟 Zhu T 细胞的 TRBC1/TRBC2 类别），
            不需要逐克隆标签；对照侧按对照 guide 做 ANOVA
  A-cdh2    每条 guide 的效应改为两个克隆不相交半的等权平均，此时 Var = E[(m1-m2)^2]/4 严格成立；
            估计对象随之变为这个等权 delta（其真值单独计算）
  B2        两条 guide 的同质信度：共享信号由 Cov(d1,d2) 给出，载荷比由 A 去噪后的方差给出；只用于 2 条 guide
  B2-anova  B2 的误差方差改用 ANOVA（含克隆分量）
  B2-cdh    B2 的误差方差改用克隆不相交两半（不需要逐克隆标签）

运行：python3 -I -B checks/sim_reliability_estimators.py   （本机约 1-3 分钟）
输出：checks/sim_reliability_estimators.log（由调用方 tee 保存）
"""
import sys
import pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "code"))
import numpy as np
import pertceil as pc

N_GENES = 400
N_CTRL_GUIDES, CTRL_CELLS_PER_GUIDE = 20, 40


# ------------------------------------------------------------------
# 模拟：参数（扰动"是什么"）与实验抽样（"测一次"）分开，便于做独立重复
# ------------------------------------------------------------------
def make_params(cfg, seed):
    rng = np.random.default_rng(seed)
    base = rng.normal(0, 1, N_GENES)
    gdir = rng.normal(0, 1, N_GENES)
    gdir /= np.linalg.norm(gdir)
    targets = []
    for _ in range(cfg["n_targets"]):
        null = bool(rng.random() < cfg["frac_null"])
        if null:
            eff_on = np.zeros(N_GENES)
        else:
            mask = rng.random(N_GENES) < 0.1
            spec = np.where(mask, rng.normal(0, 0.6, N_GENES), 0.0)
            eff_on = rng.gamma(2.0, 0.2) * cfg["global_scale"] * np.sqrt(N_GENES) * gdir + spec
        g_eff = []
        for s in cfg["scales"]:
            off = 0.0
            if cfg["offtarget_sd"] > 0:
                off = np.where(rng.random(N_GENES) < 0.1, rng.normal(0, cfg["offtarget_sd"], N_GENES), 0.0)
            g_eff.append(s * eff_on + off)
        n_k = np.asarray(cfg["cells"], int)
        p_k = n_k / n_k.sum()
        eff_w = np.sum([p * e for p, e in zip(p_k, g_eff)], axis=0)
        targets.append(dict(null=null, eff_on=eff_on, g_eff=g_eff, n_k=n_k, eff_w=eff_w))
    class_vec = rng.normal(0, cfg.get("class_sd", 0.0), N_GENES)  # TRBC1 vs TRBC2 类别的系统表达差异
    return dict(base=base, targets=targets, class_vec=class_vec)


def _clonal(rng, n, mean_vec, n_clones, clone_sd, noise_sd, class_vec=None):
    """n 个细胞来自 n_clones 个克隆（Dirichlet 不均匀大小），返回 (表达矩阵, 克隆编号)。"""
    off_id = int(rng.integers(0, 5000))  # 随机偏移：克隆 -> TRBC 类别的映射对每条 guide 独立
    if clone_sd <= 0 or n_clones <= 1:
        cid = np.arange(n) + off_id  # 每个细胞自成一簇
        X = mean_vec + rng.normal(0, noise_sd, (n, N_GENES))
    else:
        offs = rng.normal(0, clone_sd, (n_clones, N_GENES))
        c0 = rng.choice(n_clones, size=n, p=rng.dirichlet(np.full(n_clones, 0.8)))
        X = mean_vec + offs[c0] + rng.normal(0, noise_sd, (n, N_GENES))
        cid = c0 + off_id
    if class_vec is not None:
        X = X + np.outer(_CLONE_CLASS[cid % len(_CLONE_CLASS)], class_vec)
    return X, cid


def draw_experiment(params, cfg, seed):
    rng = np.random.default_rng(seed)
    base = params["base"]
    ctrl, ctrl_gid, ctrl_cid = [], [], []
    for j in range(N_CTRL_GUIDES):
        X, cc = _clonal(rng, CTRL_CELLS_PER_GUIDE, base, cfg["clones"], cfg["ctrl_clone_sd"], cfg["noise_sd"],
                        params["class_vec"])
        ctrl.append(X)
        ctrl_gid.append(np.full(CTRL_CELLS_PER_GUIDE, j))
        ctrl_cid.append(cc)
    Xc, ctrl_gid = np.vstack(ctrl), np.concatenate(ctrl_gid)
    _LAST["ctrl_cls"] = _CLONE_CLASS[np.concatenate(ctrl_cid) % len(_CLONE_CLASS)].astype(bool)
    exps = []
    for t in params["targets"]:
        guides = [_clonal(rng, n, base + e, cfg["clones"], cfg["clone_sd"], cfg["noise_sd"], params["class_vec"])
                  for n, e in zip(t["n_k"], t["g_eff"])]
        exps.append(guides)
    return Xc, ctrl_gid, exps


# ------------------------------------------------------------------
# 估计量
# ------------------------------------------------------------------
def _var_of_mean(X, clusters):
    """每个基因的样本均值方差。clusters=每细胞一簇时退化为 s^2/n；否则为 CR1 聚类稳健估计。"""
    n = X.shape[0]
    R = X - X.mean(0)
    uniq, inv = np.unique(clusters, return_inverse=True)
    C = len(uniq)
    if C == n:
        return R.var(0, ddof=1) / n
    S = np.zeros((C, X.shape[1]))
    np.add.at(S, inv, R)
    return (S ** 2).sum(0) / n ** 2 * C / (C - 1)


def _var_of_mean_anova(X, clusters):
    """单因素随机效应 ANOVA：Var(均值) = MSW/n + V_clu * sum_c p_c^2，V_clu = (MSB - MSW)/n0。
    对少数簇时 CR1 的低估更稳健（ANOVA 的方差分量估计无偏）；V_clu 可以为负，不截断（跨基因平均时抵消）。"""
    n = X.shape[0]
    uniq, inv, cnt = np.unique(clusters, return_inverse=True, return_counts=True)
    K = len(uniq)
    if K == n or K < 2:
        return X.var(0, ddof=1) / n
    M = np.zeros((K, X.shape[1]))
    np.add.at(M, inv, X)
    M /= cnt[:, None]
    msw = ((X - M[inv]) ** 2).sum(0) / (n - K)
    msb = (cnt[:, None] * (M - X.mean(0)) ** 2).sum(0) / (K - 1)
    n0 = (n - (cnt ** 2).sum() / n) / (K - 1)
    p = cnt / n
    return msw / n + (msb - msw) / n0 * (p ** 2).sum()


def est_A(guides, Xc, ctrl_gid, cluster):
    """免拆分解析信度。cluster=True 时用克隆标签（扰动）与对照 guide 标签（对照）做聚类稳健方差。"""
    n_k = np.array([g[0].shape[0] for g in guides])
    p_k = n_k / n_k.sum()
    delta = np.sum([p * g[0].mean(0) for p, g in zip(p_k, guides)], 0) - Xc.mean(0)
    vm = {False: _var_of_mean, True: _var_of_mean, "anova": _var_of_mean_anova, "cdh": _var_of_mean_cdh}[cluster]
    v = np.zeros(N_GENES)
    for p, (X, cid) in zip(p_k, guides):
        v += p ** 2 * vm(X, cid if cluster else np.arange(X.shape[0]))
    # 对照：cdh 情形下对照不需要克隆标签，按对照 guide（真实数据中总是有）做 ANOVA
    vmc = _var_of_mean_anova if cluster == "cdh" else vm
    v += vmc(Xc, ctrl_gid if cluster else np.arange(Xc.shape[0]))
    return 1.0 - np.nanmean(v) / delta.var(ddof=1), v


def _var_of_mean_cdh(X, cid):
    """只用"克隆不相交两半"（模拟 TRBC1/TRBC2 类别：每个克隆随机归入一类）估计均值方差，不需要逐克隆标签。
    d = m1 - m2 只含噪声（同一 guide、同一信号），在 Var(m_h) 约 ∝ 1/n_h 时 Var(m) ≈ w1*w2*Var(d)。
    无克隆时 cid 为每细胞一个编号，此时按奇偶号随机分两半，同样成立。"""
    cls = (_CLONE_CLASS[cid % len(_CLONE_CLASS)]).astype(bool)
    n1, n2 = cls.sum(), (~cls).sum()
    if n1 < 3 or n2 < 3:
        return np.full(X.shape[1], np.nan)
    d = X[cls].mean(0) - X[~cls].mean(0)
    n = n1 + n2
    return (n1 * n2 / n ** 2) * d ** 2


_CLONE_CLASS = np.random.default_rng(12345).integers(0, 2, 10000)
_LAST = {}  # 最近一次 draw_experiment 的对照细胞类别（供类别匹配版估计量使用）  # 克隆 -> TRBC 类别（固定随机映射）


def _halves(X, cid):
    cls = (_CLONE_CLASS[cid % len(_CLONE_CLASS)]).astype(bool)
    if cls.sum() < 3 or (~cls).sum() < 3:
        return None
    return X[cls].mean(0), X[~cls].mean(0)


def delta_cdh2(guides, Xc):
    """每条 guide 的效应 = 两个克隆不相交半的等权平均；靶基因效应按 guide 细胞数加权。任一 guide 分不出两半则返回 None。"""
    n_k = np.array([g[0].shape[0] for g in guides])
    p_k = n_k / n_k.sum()
    hs = [_halves(*g) for g in guides]
    if any(h is None for h in hs):
        return None
    m = [(a + b) / 2 for a, b in hs]
    d2 = [(a - b) ** 2 / 4 for a, b in hs]  # Var((a+b)/2) 的无偏估计（逐基因）
    return np.sum([p * x for p, x in zip(p_k, m)], 0) - Xc.mean(0), m, d2, p_k


def est_A_cdh2(guides, Xc, ctrl_gid):
    r = delta_cdh2(guides, Xc)
    if r is None:
        return np.nan, None
    delta, _, d2, p_k = r
    v = np.sum([p ** 2 * x for p, x in zip(p_k, d2)], 0) + _var_of_mean_anova(Xc, ctrl_gid)
    return 1.0 - v.mean() / delta.var(ddof=1), delta


def est_A_cdh2_cm(guides, Xc, ctrl_gid, ctrl_cls, class_diff):
    """类别匹配版 A-cdh2：
    - 扰动侧：每条 guide 效应 = (m1+m2)/2，噪声方差用 (m1 - m2 - class_diff)^2 / 4（扣除全局类别差异）
    - 对照侧：类别平衡均值 (c1+c2)/2，方差 = (Var c1 + Var c2)/4，各自按对照 guide 做 ANOVA
    class_diff 由同一实验中全部扰动的 (m1 - m2) 平均得到（全基因组筛选中极精确）。"""
    n_k = np.array([g[0].shape[0] for g in guides])
    p_k = n_k / n_k.sum()
    hs = [_halves(*g) for g in guides]
    if any(h is None for h in hs):
        return np.nan, None
    c1, c2 = Xc[ctrl_cls].mean(0), Xc[~ctrl_cls].mean(0)
    vc = (_var_of_mean_anova(Xc[ctrl_cls], ctrl_gid[ctrl_cls])
          + _var_of_mean_anova(Xc[~ctrl_cls], ctrl_gid[~ctrl_cls])) / 4
    delta = np.sum([p * (a + b) / 2 for p, (a, b) in zip(p_k, hs)], 0) - (c1 + c2) / 2
    v = np.sum([p ** 2 * (a - b - class_diff) ** 2 / 4 for p, (a, b) in zip(p_k, hs)], 0) + vc
    return 1.0 - v.mean() / delta.var(ddof=1), delta


def _part_deltas(guides, Xc, rng):
    """每条 guide 一部分；对照按细胞随机拆，份额与 guide 细胞数成比例，使加权合成 = 合并 delta。"""
    n_k = np.array([g[0].shape[0] for g in guides])
    p_k = n_k / n_k.sum()
    cuts = np.round(np.cumsum(p_k)[:-1] * Xc.shape[0]).astype(int)
    parts = np.split(rng.permutation(Xc.shape[0]), cuts)
    D = np.array([g[0].mean(0) - Xc[ip].mean(0) for g, ip in zip(guides, parts)])
    return D, p_k, parts


def est_kristof(guides, Xc, n_rep=10, seed=0):
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(n_rep):
        D, w, _ = _part_deltas(guides, Xc, rng)
        S = np.cov(D)  # 3x3，跨基因的协方差
        s12, s13, s23 = S[0, 1], S[0, 2], S[1, 2]
        if min(s12, s13, s23) <= 0:
            out.append(np.nan)  # 不满足同质模型（某对 guide 不正相关）
            continue
        lam = np.sqrt([s12 * s13 / s23, s12 * s23 / s13, s13 * s23 / s12])  # lambda_k * sqrt(V_t)
        out.append(float((w @ lam) ** 2 / (w @ S @ w)))
    return float(np.nanmedian(out)) if np.any(np.isfinite(out)) else np.nan


def est_B2(guides, Xc, n_rep=10, seed=0, anova=False, cdh=False):
    """两条 guide：lambda1*lambda2*V = Cov(d1,d2)；lambda1/lambda2 = sqrt((Var d1 - e1)/(Var d2 - e2))，
    e_k 为第 k 部分（含其对照份额）的平均测量误差方差（按细胞计算，不含克隆修正）。"""
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(n_rep):
        D, w, parts = _part_deltas(guides, Xc, rng)
        S = np.cov(D)
        def _vg(g):
            if cdh:
                return _var_of_mean_cdh(g[0], g[1])
            return _var_of_mean_anova(g[0], g[1]) if anova else _var_of_mean(g[0], np.arange(g[0].shape[0]))
        e = np.array([np.nanmean(_vg(g) + _var_of_mean(Xc[ip], np.arange(len(ip))))
                      for g, ip in zip(guides, parts)])
        a, b = S[0, 0] - e[0], S[1, 1] - e[1]
        if S[0, 1] <= 0 or a <= 0 or b <= 0:
            out.append(np.nan)
            continue
        r = np.sqrt(a / b)
        sig = w[0] ** 2 * S[0, 1] * r + w[1] ** 2 * S[0, 1] / r + 2 * w[0] * w[1] * S[0, 1]
        out.append(float(sig / (w @ S @ w)))
    return float(np.nanmedian(out)) if np.any(np.isfinite(out)) else np.nan


# ------------------------------------------------------------------
# 运行一个情形
# ------------------------------------------------------------------
def run_scenario(name, cfg, seed=0):
    params = make_params(cfg, seed)
    Xc, cg, exps = draw_experiment(params, cfg, seed + 100)
    ctrl_cls = _LAST["ctrl_cls"].copy()
    Xc2, _, exps2 = draw_experiment(params, cfg, seed + 200)  # 独立重复（只用于核对真值定义）
    k = len(cfg["scales"])
    diffs = [np.subtract(*h) for guides in exps for g in guides if (h := _halves(*g)) is not None]
    class_diff = np.mean(diffs, 0)
    rows = []
    for t, guides, guides2 in zip(params["targets"], exps, exps2):
        Xall = np.vstack([g[0] for g in guides])
        delta = Xall.mean(0) - Xc.mean(0)
        delta2 = np.vstack([g[0] for g in guides2]).mean(0) - Xc2.mean(0)
        if t["null"]:
            tr = tr_sh = 0.0
        else:
            tr = pc.pearson(t["eff_w"], delta) ** 2
            tr_sh = pc.pearson(t["eff_on"], delta) ** 2
        redo = pc.pearson(delta, delta2)
        est = {}
        est["RH-SB"] = pc.split_half_reliability(Xall, Xc, n_rep=50, split_control=True, seed=0)[0]
        est["G-SB"] = pc.guide_reliability({i: g[0] for i, g in enumerate(guides)}, Xc,
                                           n_ctrl_rep=10, seed=0, min_cells=2)[0]
        est["A-naive"] = est_A(guides, Xc, cg, cluster=False)[0]
        est["A-clust"] = est_A(guides, Xc, cg, cluster=True)[0]
        est["A-anova"] = est_A(guides, Xc, cg, cluster="anova")[0]
        est["A-cdh"] = est_A(guides, Xc, cg, cluster="cdh")[0]
        rA2, dA2 = est_A_cdh2(guides, Xc, cg)
        est["A-cdh2"] = rA2
        tr_c = np.nan if dA2 is None else (0.0 if t["null"] else pc.pearson(t["eff_w"], dA2) ** 2)
        rC, dC = est_A_cdh2_cm(guides, Xc, cg, ctrl_cls, class_diff)
        est["A-cdh2cm"] = rC
        tr_cm = np.nan if dC is None else (0.0 if t["null"] else pc.pearson(t["eff_w"], dC) ** 2)
        est["Kristof"] = est_kristof(guides, Xc) if k == 3 else np.nan
        est["B2"] = est_B2(guides, Xc) if k == 2 else np.nan
        est["B2-anova"] = est_B2(guides, Xc, anova=True) if k == 2 else np.nan
        est["B2-cdh"] = est_B2(guides, Xc, cdh=True) if k == 2 else np.nan
        rows.append(dict(null=t["null"], tr=tr, tr_sh=tr_sh, tr_cdh2=tr_c, tr_cm=tr_cm, redo=redo, **est))
    return rows


def summarize(name, rows, note=""):
    names = ["RH-SB", "G-SB", "Kristof", "B2", "B2-anova", "B2-cdh", "A-naive", "A-clust", "A-anova", "A-cdh", "A-cdh2", "A-cdh2cm"]
    nn = [r for r in rows if not r["null"]]
    nl = [r for r in rows if r["null"]]
    tr = np.array([r["tr"] for r in nn])
    tr_sh = np.array([r["tr_sh"] for r in nn])
    redo = np.array([r["redo"] for r in nn])
    print(f"\n### {name}  {note}")
    print(f"有效应 {len(nn)} 个 | 真值 rho_true 中位 {np.median(tr):.3f}（范围 {tr.min():.2f}-{tr.max():.2f}）"
          f" | rho_shared {np.median(tr_sh):.3f} | 独立重复相关 rho_redo {np.median(redo):.3f} | 零效应 {len(nl)} 个")
    print(f"{'估计量':<9}{'偏差中位':>9}{'RMSE':>8}{'偏差vs共享':>11}{'oracle η中位':>13}{'零效应中位':>11}{'零效应ρ̂≥0.5':>13}{'nan比例':>9}")
    for m in names:
        key = {"A-cdh2": "tr_cdh2", "A-cdh2cm": "tr_cm"}.get(m, "tr")
        tr = np.array([r[key] for r in nn], float)
        v = np.array([r[m] for r in nn], float)
        if np.all(np.isnan(v)):
            continue
        ok = np.isfinite(v) & np.isfinite(tr)
        bias = np.median(v[ok] - tr[ok])
        rmse = np.sqrt(np.mean((v[ok] - tr[ok]) ** 2))
        bias_sh = np.median(v[ok] - tr_sh[ok])
        with np.errstate(invalid="ignore", divide="ignore"):
            eta = np.sqrt(tr[ok]) / np.sqrt(v[ok])  # 完美预测器的 r = sqrt(rho_true)
        eta_med = np.nanmedian(np.where(v[ok] > 0, eta, np.nan))
        z = np.array([r[m] for r in nl], float)
        z = z[np.isfinite(z)]
        z_med = np.median(z) if len(z) else np.nan
        z_fr = np.mean(z >= 0.5) if len(z) else np.nan
        print(f"{m:<9}{bias:>+9.3f}{rmse:>8.3f}{bias_sh:>+11.3f}{eta_med:>13.3f}{z_med:>11.3f}{z_fr:>13.2f}{1 - ok.mean():>9.2f}")


BASE = dict(n_targets=80, frac_null=0.25, global_scale=0.25, scales=[1.0, 1.0, 1.0], cells=[80, 80, 80],
            clones=5, clone_sd=0.0, ctrl_clone_sd=0.0, offtarget_sd=0.0, noise_sd=1.0)

SCENARIOS = [
    ("S0 基线：3 guide 等效、等细胞、无克隆", {}),
    ("S1 guide 效力 1/0.6/0.2（D3）", dict(scales=[1.0, 0.6, 0.2])),
    ("S2 效力不等 + 细胞数 120/40/40", dict(scales=[1.0, 0.6, 0.2], cells=[120, 40, 40])),
    ("S3 克隆（每 guide 5 克隆, sd 0.35）", dict(clone_sd=0.35)),
    ("S4 克隆 + 效力不等", dict(clone_sd=0.35, scales=[1.0, 0.6, 0.2])),
    ("S5 脱靶（guide 特异效应 sd 0.6）", dict(offtarget_sd=0.6)),
    ("S6 低细胞数（每 guide 25）", dict(cells=[25, 25, 25])),
    ("S7 对照也有克隆（对照 guide 内 5 克隆）", dict(ctrl_clone_sd=0.35, clone_sd=0.35)),
    ("S8 两条 guide，效力 1/0.4", dict(scales=[1.0, 0.4], cells=[100, 100])),
    ("S9 两条 guide，效力 1/0.4 + 克隆", dict(scales=[1.0, 0.4], cells=[100, 100], clone_sd=0.35)),
    # --- 稳健性：每 guide 克隆数（K）与 TRBC 类别系统效应 ---
    ("R1 克隆 K=2 + 效力不等", dict(clone_sd=0.35, clones=2, scales=[1.0, 0.6, 0.2])),
    ("R2 克隆 K=20 + 效力不等", dict(clone_sd=0.35, clones=20, scales=[1.0, 0.6, 0.2])),
    ("R3 克隆 K=80 + 效力不等", dict(clone_sd=0.35, clones=80, scales=[1.0, 0.6, 0.2])),
    ("R4 克隆 K=20 + 效力不等 + 类别效应 sd 0.2", dict(clone_sd=0.35, clones=20, scales=[1.0, 0.6, 0.2], class_sd=0.2)),
    ("R5 无克隆 + 类别效应 sd 0.2", dict(class_sd=0.2)),
]

if __name__ == "__main__":
    print("S1 信度估计量模拟 | 基因数 400 | 对照 20 guide x 40 细胞 | 每情形 80 个靶基因（约 25% 零效应）")
    print("偏差 = 估计值 - rho_true（有效应靶基因）；oracle η = 完美预测器的天花板效率，理想值 1")
    for i, (name, over) in enumerate(SCENARIOS):
        cfg = {**BASE, **over}
        rows = run_scenario(name, cfg, seed=10 * i)
        summarize(name, rows)
