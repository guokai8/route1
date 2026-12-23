"""
test_synthetic.py —— 在已知真值的合成数据上验证 pertceil 核心函数（计划书步骤 1.0）
运行：python test_synthetic.py
输出：每项检查 PASS/FAIL 及数值；全部通过时退出码为 0
"""
import sys
import pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))

import numpy as np

import pertceil as pc

try:
    from sklearn.linear_model import LinearRegression
    HAVE_SK = True
except ImportError:
    HAVE_SK = False
    print("[注意] 未安装 sklearn：第 3 部分改用 numpy 替代实现（尺度模型 = 最小二乘，权重 = numpy 逻辑回归）。"
          "pc.covariate_shift_weights 与默认梯度提升尺度模型未被测试，需在完整环境中重跑本脚本。\n")


class NpLinear:
    """numpy 最小二乘回归，接口与 sklearn 回归器一致（仅在缺 sklearn 时使用）。
    poly=True 时加入各特征的平方项。"""

    def __init__(self, poly=False):
        self.poly = poly

    def _X(self, F):
        F = np.asarray(F, float)
        cols = [np.ones(len(F)), *F.T]
        if self.poly:
            cols += list((F ** 2).T)
        return np.column_stack(cols)

    def fit(self, F, y):
        self.w, *_ = np.linalg.lstsq(self._X(F), y, rcond=None)
        return self

    def predict(self, F):
        return self._X(F) @ self.w


def np_logistic_weights(F_cal, F_test, iters=50):
    """numpy 牛顿法逻辑回归估计似然比权重（与 pc.covariate_shift_weights 同一公式）。"""
    X = np.vstack([F_cal, F_test])
    mu, sd = X.mean(0), X.std(0) + 1e-12
    Z = np.column_stack([np.ones(len(X)), (X - mu) / sd])
    y = np.r_[np.zeros(len(F_cal)), np.ones(len(F_test))]
    w = np.zeros(Z.shape[1])
    for _ in range(iters):
        p = 1 / (1 + np.exp(-Z @ w))
        H = Z.T @ (Z * (p * (1 - p))[:, None]) + 1e-6 * np.eye(Z.shape[1])
        w += np.linalg.solve(H, Z.T @ (y - p))
    p = np.clip(1 / (1 + np.exp(-Z @ w)), 1e-4, 1 - 1e-4)
    r = p / (1 - p) * (len(F_cal) / len(F_test))
    return r[:len(F_cal)], r[len(F_cal):]


RESULTS = []


def check(name, cond, detail):
    RESULTS.append(bool(cond))
    print(f"[{'PASS' if cond else 'FAIL'}] {name} | {detail}")


# ---------- 0. 公式 ----------
check("Spearman-Brown(0.5, k=2) = 2/3",
      abs(pc.spearman_brown(0.5, 2) - 2 / 3) < 1e-12, f"{pc.spearman_brown(0.5, 2):.6f}")
check("ceiling_efficiency(0.6, 0.81) = 0.6/0.9",
      abs(pc.ceiling_efficiency(0.6, 0.81) - 2 / 3) < 1e-12, f"{pc.ceiling_efficiency(0.6, 0.81):.6f}")
check("rho < 0.5 时 eta 为 nan", np.isnan(pc.ceiling_efficiency(0.5, 0.3)), "nan")

# ---------- 1. 信度与克隆膨胀 ----------
sim = pc.simulate_screen(seed=1)
Xc = sim["Xc"]
rows = []
for t, guides in sim["X_by_target"].items():
    Xall = np.vstack(list(guides.values()))
    ra, _ = pc.split_half_reliability(Xall, Xc, n_rep=50, split_control=False, seed=0)
    rb, _ = pc.split_half_reliability(Xall, Xc, n_rep=50, split_control=True, seed=0)
    rc, _, _ = pc.matched_random_reliability(guides, Xc, n_rep=20, seed=0)
    rd, _, _ = pc.guide_reliability(guides, Xc, n_ctrl_rep=10, seed=0)
    obs = Xall.mean(0) - Xc.mean(0)
    true = 0.0 if sim["is_null"][t] else pc.pearson(sim["true_effect"][t], obs) ** 2
    rows.append((sim["is_null"][t], ra, rb, rc, rd, true))

null = np.array([r[0] for r in rows])
ra, rb, rc, rd, tr = np.array([r[1:] for r in rows], float).T
print(f"  靶基因数: {len(rows)}（零效应 {int(null.sum())}）")
print(f"  中位数 [零效应]  a={np.median(ra[null]):.3f} b={np.median(rb[null]):.3f} "
      f"c={np.median(rc[null]):.3f} d={np.median(rd[null]):.3f} 真值=0")
print(f"  中位数 [有效应]  a={np.median(ra[~null]):.3f} b={np.median(rb[~null]):.3f} "
      f"c={np.median(rc[~null]):.3f} d={np.median(rd[~null]):.3f} 真值={np.median(tr[~null]):.3f}")

check("零效应靶基因：sgRNA 级信度中位数 < 0.15",
      np.median(rd[null]) < 0.15, f"median={np.median(rd[null]):.3f}")
check("零效应靶基因：随机对半信度中位数 > 0.3（被克隆抬高）",
      np.median(rb[null]) > 0.3, f"median={np.median(rb[null]):.3f}")
dev = np.median(np.abs(rd[~null] - tr[~null]))
check("有效应靶基因：sgRNA 级信度 ≈ 真实信度（中位绝对偏差 < 0.08）", dev < 0.08, f"median|diff|={dev:.3f}")
frac = np.mean(rb[~null] > tr[~null])
check("有效应靶基因：随机对半在 >80% 靶基因上高估", frac > 0.8, f"frac={frac:.2f}")
dsh = np.mean(ra - rb)
check("共享对照带来额外膨胀（a-b 均值 > 0）", dsh > 0, f"mean(a-b)={dsh:.4f}")
dm = np.median(np.abs(rc - rb))
check("按组大小匹配的随机分组 ≈ 随机对半（|c-b| 中位数 < 0.1）", dm < 0.1, f"median|c-b|={dm:.3f}")

eta_d = np.array([pc.ceiling_efficiency(np.sqrt(t), r) for t, r in zip(tr[~null], rd[~null])])
eta_b = np.array([pc.ceiling_efficiency(np.sqrt(t), r) for t, r in zip(tr[~null], rb[~null])])
check("完美预测器：sgRNA 级天花板下 eta 中位数在 1±0.1",
      abs(np.nanmedian(eta_d) - 1) < 0.1, f"median eta_d={np.nanmedian(eta_d):.3f}")
check("完美预测器：随机对半天花板下 eta 更低（虚假的提升空间）",
      np.nanmedian(eta_b) < np.nanmedian(eta_d) - 0.05, f"median eta_b={np.nanmedian(eta_b):.3f}")

# ---------- 2. 全局方向 ----------
V = None
D = None
for n_ctrl, must in [(2000, True), (400, False)]:
    s2 = pc.simulate_screen(seed=2, n_ctrl=n_ctrl)
    mu = s2["Xc"].mean(0)
    D = np.stack([np.vstack(list(g.values())).mean(0) - mu for g in s2["X_by_target"].values()])
    V = pc.global_directions(D, k=1)
    cosv = abs(pc.cosine(V[0], s2["global_dir"]))
    if must:
        check(f"全局方向估计（对照 {n_ctrl} 个细胞）余弦 > 0.9", cosv > 0.9, f"cos={cosv:.3f}")
    else:
        print(f"  [INFO] 对照仅 {n_ctrl} 个细胞时余弦={cosv:.3f}（对照噪声会污染全局方向，见计划书 1.4）")
f = pc.remove_global(V)
check("remove_global 后与全局方向正交", abs(V[0] @ f(D[0])) < 1e-8, f"{V[0] @ f(D[0]):.2e}")
V_loo = pc.global_directions(D, k=1, exclude=[0])
check("留一估计的方向与全量估计几乎一致", abs(pc.cosine(V_loo[0], V[0])) > 0.98,
      f"cos={abs(pc.cosine(V_loo[0], V[0])):.4f}")

# ---------- 3. 保形校准 ----------
rng = np.random.default_rng(0)


def gen(n, shift=0.0):
    F = rng.normal(0, 1, (n, 3))
    F[:, 1] += shift
    s = np.exp(0.5 * F[:, 0] + 0.4 * F[:, 1] ** 2)
    return F, np.abs(rng.normal(0, s))


FA, eA = gen(1500)
FB, eB = gen(1500)
FT, eT = gen(3000)
flex_model = None if HAVE_SK else NpLinear(poly=True)      # None = 默认梯度提升树
nc = pc.NormalizedConformal(alpha=0.1, scale_model=flex_model).fit_scale(FA, eA).calibrate(FB, eB)
cov = np.mean(eT <= nc.upper(FT))
check("局部自适应保形：同分布覆盖率 0.90±0.03", abs(cov - 0.9) < 0.03, f"coverage={cov:.3f}")
q_w = pc.weighted_conformal_upper(nc.scores_, np.ones(len(nc.scores_)), np.ones(1), np.ones(1), alpha=0.1)[0]
check("权重全为 1 时加权分位数 = 普通分位数", abs(q_w - nc.q_) < 1e-12, f"{q_w:.6f} vs {nc.q_:.6f}")

lin_model = LinearRegression() if HAVE_SK else NpLinear(poly=False)   # 故意设错：无法表达平方项
nc2 = pc.NormalizedConformal(alpha=0.1, scale_model=lin_model).fit_scale(FA, eA).calibrate(FB, eB)
FS, eS = gen(3000, shift=1.0)
cov_unw = np.mean(eS <= nc2.upper(FS))
w_cal, w_test = (pc.covariate_shift_weights if HAVE_SK else np_logistic_weights)(FB, FS)
ess = w_cal.sum() ** 2 / (w_cal ** 2).sum()
up = pc.weighted_conformal_upper(nc2.scores_, w_cal, w_test, nc2.scale(FS), alpha=0.1)
cov_w = np.mean(eS <= up)
check("协变量移位：加权保形比不加权更接近 0.90",
      (cov_w - cov_unw > 0.02) and abs(cov_w - 0.9) < 0.04,
      f"unweighted={cov_unw:.3f}, weighted={cov_w:.3f}, ESS={ess:.0f}/{len(w_cal)}, "
      f"inf比例={np.mean(np.isinf(up)):.3f}")

# ---------- 4. 选择性预测 ----------
_, risk, aurc, eaurc = pc.risk_coverage(-nc.upper(FT), eT)
check("风险-覆盖：AURC 低于随机弃答（= 平均误差）", aurc < eT.mean(),
      f"AURC={aurc:.3f}, random={eT.mean():.3f}, E-AURC={eaurc:.3f}")

print(f"\n通过 {sum(RESULTS)}/{len(RESULTS)}")
sys.exit(0 if all(RESULTS) else 1)
