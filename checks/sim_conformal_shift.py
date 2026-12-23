"""
sim_conformal_shift.py —— 阶段 1 · S3：分布移位下逐扰动误差上界的保形方法比较（PLAN_v2 第 3、4 阶段）

问题：校准扰动与测试扰动分布不同时（留出基因家族、研究少的基因、低信度扰动），哪种保形变体能保持
      (i) 边际覆盖 90%、(ii) 各子组（按测量前可得的信度预测 rho_tilde、新颖度 nu 分三档）的覆盖、(iii) 较窄的上界？

生成模型（每个扰动一个标量误差 e = 1 - r，r = 预测与观测 delta 的 Pearson）
  基因家族 fam ∈ {0..9}；文献数 s ~ 对数正态；新颖度 nu（与训练扰动的距离）随 fam（8、9 更新颖）和 1/s 增大
  真实信度 rho ~ Beta，研究多的基因信度略高；rho_tilde = rho 的带噪预测（测量前特征，如靶基因表达、预期细胞数）
  模型缺口 g = clip(0.25 + 0.35*nu + 隐藏家族缺口 + 噪声)；无噪声相关 c = sqrt(1-g^2)
  r = c*sqrt(rho) + 测量噪声（sd 随 rho 降低而增大）；e = 1 - r
  隐藏家族缺口（hidden）：家族 8、9 有额外的、特征中看不到的缺口 → 违反"纯协变量移位"，检验方法的极限
可用特征 x = (nu, rho_tilde, log s)；家族标签只用于定义移位
移位划分：random；tilt_*（倾斜抽样，有重叠：family 测试约 70% 来自家族 8、9 / study 偏向研究少 / reliability 偏向低 rho_tilde）；
          hard_*（硬截断，无重叠：测试 = 家族 8、9 / 文献数最低 30% / rho_tilde 最低 30%），用于看极限
方法（均为分裂保形：A 集拟合尺度模型 / 权重模型，B 集校准，T 集测试）
  SCP        分数 = e
  NCP-nu     分数 = e / sigma(nu)                         （只用新颖度，类比 NN 距离类置信度）
  NCP-full   分数 = e / sigma(nu, rho_tilde, log s)
  WCP        NCP-full 分数 + 似然比权重（逻辑回归区分 A 与一半测试特征，交叉拟合，权重按 99% 分位截断）
  Mondrian   NCP-full 分数，按 rho_tilde 三档分别校准
  CondConf   NCP-full 分数，Gibbs–Cherian 条件保形，Phi = [1, rho_tilde 四档指示, nu, log s]（conditionalconformal 包；
             exact=True 在 numpy 2.x 下报错，用 exact=False 的二分搜索，非随机化版本，略保守）
运行：.venv/bin/python -I -B checks/sim_conformal_shift.py [重复次数]
"""
import sys
import pathlib
import warnings

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "code"))
import pertceil as pc  # noqa: E402
from conditionalconformal import CondConf  # noqa: E402
from sklearn.linear_model import LogisticRegression  # noqa: E402
from sklearn.preprocessing import StandardScaler  # noqa: E402
from sklearn.pipeline import make_pipeline  # noqa: E402

warnings.filterwarnings("ignore")
ALPHA = 0.1
N_POP, N_A, N_B, N_T = 8000, 600, 600, 400


def population(rng, hidden=0.15):
    fam = rng.integers(0, 10, N_POP)
    logs = rng.normal(3.0, 1.2, N_POP)  # log 文献数
    nu = np.clip(0.3 + 0.35 * (fam >= 8) - 0.12 * (logs - 3.0) + rng.normal(0, 0.15, N_POP), 0, 1.5)
    rho = rng.beta(2 + 0.6 * np.clip(logs - 1, 0, None), 2.5)
    rho_t = np.clip(rho + rng.normal(0, 0.12, N_POP), 0.01, 0.99)
    g = np.clip(0.25 + 0.35 * nu + hidden * (fam >= 8) + rng.normal(0, 0.08, N_POP), 0, 0.98)
    c = np.sqrt(1 - g ** 2)
    r = c * np.sqrt(rho) + rng.normal(0, 0.05 + 0.15 * (1 - rho), N_POP)
    e = np.clip(1 - r, 1e-3, None)
    X = np.c_[nu, rho_t, logs]
    return dict(fam=fam, logs=logs, nu=nu, rho=rho, rho_t=rho_t, e=e, X=X)


def _tilt_sample(rng, pool, w, n):
    w = w[pool] / w[pool].sum()
    return rng.choice(pool, n, replace=False, p=w)


def split(rng, P, kind):
    """hard_*：硬截断（测试特征完全不在校准支撑内，用来看极限）；tilt_*：倾斜抽样（分布不同但有重叠，更接近实际）。"""
    idx = np.arange(N_POP)
    z_s = P["logs"] - P["logs"].mean()
    z_r = (P["rho_t"] - P["rho_t"].mean()) / P["rho_t"].std()
    fam89 = (P["fam"] >= 8).astype(float)
    if kind == "random":
        T = rng.choice(idx, N_T, replace=False)
        AB = rng.choice(np.setdiff1d(idx, T), N_A + N_B, replace=False)
        return AB[:N_A], AB[N_A:], T
    if kind.startswith("hard_"):
        key = kind[5:]
        if key == "family":
            test_pool, src_pool = idx[P["fam"] >= 8], idx[P["fam"] < 8]
        elif key == "study":
            cut = np.quantile(P["logs"], 0.3)
            test_pool, src_pool = idx[P["logs"] <= cut], idx[P["logs"] > cut]
        else:
            cut = np.quantile(P["rho_t"], 0.3)
            test_pool, src_pool = idx[P["rho_t"] <= cut], idx[P["rho_t"] > cut]
        T = rng.choice(test_pool, N_T, replace=False)
        AB = rng.choice(np.setdiff1d(src_pool, T), N_A + N_B, replace=False)
        return AB[:N_A], AB[N_A:], T
    key = kind[5:]
    if key == "family":   # 测试约 70% 来自家族 8、9；校准约 5%
        w_t, w_s = np.where(fam89 > 0, 7.0, 0.375), np.where(fam89 > 0, 0.25, 1.2)
    elif key == "study":  # 测试偏向研究少的基因，校准偏向研究多的
        w_t, w_s = np.exp(-1.0 * z_s), np.exp(0.6 * z_s)
    else:                 # 测试偏向低信度
        w_t, w_s = np.exp(-1.2 * z_r), np.exp(0.6 * z_r)
    T = _tilt_sample(rng, idx, w_t, N_T)
    AB = _tilt_sample(rng, np.setdiff1d(idx, T), w_s, N_A + N_B)
    return AB[:N_A], AB[N_A:], T


def fit_scale(X, e):
    return pc.NormalizedConformal(alpha=ALPHA).fit_scale(X, e)


def scp_q(scores):
    n = len(scores)
    k = int(np.ceil((n + 1) * (1 - ALPHA)))
    return np.inf if k > n else float(np.sort(scores)[k - 1])


def wcp_weights(X_src, X_tgt, rng):
    """逻辑回归似然比；权重 = p/(1-p) * n_src/n_tgt，按 99% 分位截断。"""
    clf = make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=2000))
    y = np.r_[np.zeros(len(X_src)), np.ones(len(X_tgt))]
    clf.fit(np.vstack([X_src, X_tgt]), y)

    def w(Xq):
        p = np.clip(clf.predict_proba(Xq)[:, 1], 1e-4, 1 - 1e-4)
        return p / (1 - p) * len(X_src) / len(X_tgt)
    return w


def rho_bins(rt, edges):
    return np.digitize(rt, edges)


def run_one(rng, P, kind):
    A, B, T = split(rng, P, kind)
    X, e = P["X"], P["e"]
    ups = {}
    # SCP
    ups["SCP"] = np.full(len(T), scp_q(e[B]))
    # NCP-nu
    m_nu = fit_scale(X[A][:, [0]], e[A])
    q = scp_q(e[B] / m_nu.scale(X[B][:, [0]]))
    ups["NCP-nu"] = m_nu.scale(X[T][:, [0]]) * q
    # NCP-full
    m = fit_scale(X[A], e[A])
    sB, sT = m.scale(X[B]), m.scale(X[T])
    scB = e[B] / sB
    ups["NCP-full"] = sT * scp_q(scB)
    # WCP（交叉拟合：权重模型用 A 的特征 vs 测试的一半特征；在 B 与另一半测试上应用）
    half = rng.permutation(len(T))
    T1, T2 = half[: len(T) // 2], half[len(T) // 2:]
    wfun = wcp_weights(X[A], X[T][T1], rng)
    wB = wfun(X[B])
    wT = wfun(X[T])
    cap = np.quantile(np.r_[wB, wT], 0.99)
    wB, wT = np.minimum(wB, cap), np.minimum(wT, cap)
    up_w = pc.weighted_conformal_upper(scB, wB, wT, sT, alpha=ALPHA)
    ess = wB.sum() ** 2 / (wB ** 2).sum()
    # WCP 只在 T2 上评估（T1 参与了权重拟合）；其余方法在 T2 上评估，保证可比
    ups["WCP"] = up_w
    # Mondrian（rho_tilde 三档，档界用 A 集分位数）
    edges = np.quantile(X[A][:, 1], [1 / 3, 2 / 3])
    bB, bT = rho_bins(X[B][:, 1], edges), rho_bins(X[T][:, 1], edges)
    qm = {b: scp_q(scB[bB == b]) for b in range(3)}
    ups["Mondrian"] = sT * np.array([qm[b] for b in bT])
    # CondConf
    e4 = np.quantile(X[A][:, 1], [0.25, 0.5, 0.75])

    def phi(x):
        x = np.atleast_2d(x)
        b = np.digitize(x[:, 1], e4)
        return np.c_[np.eye(4)[b], x[:, 0], x[:, 2]]
    cc = CondConf(score_fn=lambda x, y: y, Phi_fn=phi)
    cc.setup_problem(X[B], scB)
    cut = np.full(len(T), np.nan)
    for j in T2:  # 只在评估子集上计算（每点一次二分搜索）
        cut[j] = float(np.ravel(cc.predict(1 - ALPHA, X[T][j:j + 1], lambda s, x: s, exact=False))[0])
    ups["CondConf"] = sT * cut
    eT = e[T]
    # 评估子集：T2；子组 = 测试集内 rho_tilde 与 nu 三分位
    ev = T2
    rt_b = rho_bins(X[T][:, 1], np.quantile(X[T][:, 1], [1 / 3, 2 / 3]))
    nu_b = rho_bins(X[T][:, 0], np.quantile(X[T][:, 0], [1 / 3, 2 / 3]))
    out = {}
    for k, u in ups.items():
        cov = eT[ev] <= u[ev]
        sub = [cov[rt_b[ev] == b].mean() for b in range(3)] + [cov[nu_b[ev] == b].mean() for b in range(3)]
        fin = np.isfinite(u[ev])
        out[k] = dict(cov=cov.mean(), worst=min(sub), low_rho=sub[0], high_nu=sub[5],
                      width=np.median(u[ev][fin]) if fin.any() else np.inf, inf=1 - fin.mean())
    out["_ess"] = ess
    return out


def main(reps=20, hidden=0.15):
    rng = np.random.default_rng(2026)
    print(f"alpha={ALPHA}（目标覆盖 0.90）| 每次：A {N_A} / B {N_B} / T {N_T}（评估 T 的一半）| 重复 {reps} 次 | 隐藏家族缺口 {hidden}")
    for kind, hid in [("random", hidden), ("tilt_family", 0.0), ("tilt_family", hidden), ("tilt_study", hidden),
                      ("tilt_reliability", hidden), ("hard_family", hidden), ("hard_study", hidden),
                      ("hard_reliability", hidden)]:
        res = [run_one(rng, population(rng, hid), kind) for _ in range(reps)]
        print(f"\n### 移位 = {kind}（隐藏家族缺口 {hid}）   （WCP 的 Kish ESS 中位 {np.median([r['_ess'] for r in res]):.0f}/{N_B}）")
        print(f"{'方法':<10}{'边际覆盖':>9}{'(sd)':>7}{'最差子组':>9}{'低ρ̃档':>8}{'高ν档':>8}{'上界中位':>9}{'∞比例':>7}")
        for k in ["SCP", "NCP-nu", "NCP-full", "WCP", "Mondrian", "CondConf"]:
            v = {m: np.array([r[k][m] for r in res]) for m in res[0][k]}
            print(f"{k:<10}{v['cov'].mean():>9.3f}{v['cov'].std():>7.3f}{v['worst'].mean():>9.3f}{v['low_rho'].mean():>8.3f}"
                  f"{v['high_nu'].mean():>8.3f}{np.median(v['width']):>9.3f}{v['inf'].mean():>7.2f}")


if __name__ == "__main__":
    reps = int(sys.argv[1]) if len(sys.argv) > 1 else 20
    hidden = float(sys.argv[2]) if len(sys.argv) > 2 else 0.15
    main(reps, hidden)
