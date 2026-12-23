"""
sim_confidence_mechanism.py —— 阶段 1 · S2：H-E2 机制模拟（PLAN_v2 第 3 节）

问题：如果某个置信度只是在跟踪"测量质量"（信度 / 效应幅度），而不含模型自身的知识，
      它在原始准确度 r 上会不会仍然"看起来很好"？我们的诊断（以 eta = r/sqrt(rho) 为目标、条件于实测信度的偏相关）
      能否把它与真正反映模型知识的置信度区分开？

生成模型（每个扰动 i，G 个基因）
  真实效应 d_i = a_i * u_i（u_i 随机方向，幅度 a_i ~ Gamma）
  观测 delta_i = d_i + 噪声，噪声 sd = sigma / sqrt(n_i)（n_i 细胞数 ~ 对数均匀）→ 信度 rho_i 由 a_i、n_i 决定
  模型预测 p_i = sqrt(1-g_i^2) * d_i/|d_i| * a_i + g_i * a_i * v_i（v_i 与 u_i 正交的随机方向）
      g_i ~ Uniform(0, 1) 为"模型缺口"，与 rho_i 独立 → 真实（无噪声）相关 = sqrt(1-g_i^2)
置信度
  C_norm   预测范数 |p_i|（≈ a_i，模拟"跟踪效应幅度"的置信度，如 PRESCRIBE / NN 距离的主要成分）
  C_rho    实测信度 rho_hat_i（oracle，测量后才知道）
  C_model  -g_i（真实模型知识，oracle 上限）
  C_mix    0.5*秩(C_norm) + 0.5*秩(C_model)（两者都含）
  C_rand   随机
指标
  r_i   = corr(p_i, delta_i)；eta_i = r_i / sqrt(rho_hat_i)（rho_hat_i 来自独立的半样本相关 + Spearman-Brown 解析近似）
  Spearman(C, r)、Spearman(C, eta)、偏 Spearman(C, r | rho_hat)
  AUGRC（Traub 2024 的广义风险曲线下面积，误差 = 1 - r 或 1 - eta；越低越好）
运行：python3 -I -B checks/sim_confidence_mechanism.py
"""
import numpy as np

RNG = np.random.default_rng(7)
N_PERT, G = 600, 500


def rank(x):
    return np.argsort(np.argsort(x)).astype(float)


def spearman(a, b):
    return float(np.corrcoef(rank(a), rank(b))[0, 1])


def partial_spearman(a, b, z):
    """秩偏相关：a、b 的秩分别对 z 的秩做线性回归后的残差相关。"""
    ra, rb, rz = rank(a), rank(b), rank(z)
    Z = np.c_[np.ones_like(rz), rz]
    ea = ra - Z @ np.linalg.lstsq(Z, ra, rcond=None)[0]
    eb = rb - Z @ np.linalg.lstsq(Z, rb, rcond=None)[0]
    return float(np.corrcoef(ea, eb)[0, 1])


def augrc(conf, err):
    """广义风险 = 已接受样本的误差之和 / 总数；对所有接受数 k 取平均。conf 越大越先接受。"""
    e = np.asarray(err, float)[np.argsort(-np.asarray(conf, float), kind="stable")]
    return float(np.mean(np.cumsum(e) / len(e)))


def unit(v):
    return v / np.linalg.norm(v)


def simulate(SIGMA):
    a = RNG.gamma(2.0, 1.0, N_PERT)
    n = np.exp(RNG.uniform(np.log(20), np.log(400), N_PERT)).astype(int)
    g = RNG.uniform(0, 1, N_PERT)
    rows = []
    for i in range(N_PERT):
        u = unit(RNG.normal(size=G))
        v = RNG.normal(size=G)
        v = unit(v - (v @ u) * u)
        d = a[i] * u
        sd = SIGMA / np.sqrt(n[i])
        # 两个独立半样本（各 n/2 个细胞），合并 = 全样本观测
        h1 = d + RNG.normal(0, sd * np.sqrt(2), G)
        h2 = d + RNG.normal(0, sd * np.sqrt(2), G)
        delta = (h1 + h2) / 2
        r_half = np.corrcoef(h1, h2)[0, 1]
        rho_hat = 2 * r_half / (1 + r_half)
        p = a[i] * (np.sqrt(1 - g[i] ** 2) * u + g[i] * v)
        r = np.corrcoef(p, delta)[0, 1]
        rho_true = (a[i] ** 2 / G) / (a[i] ** 2 / G + sd ** 2)  # 跨基因信号方差 / (信号 + 噪声)
        rows.append((a[i], n[i], g[i], rho_hat, np.linalg.norm(p), r, rho_true))
    return np.array(rows)


def report(SIGMA):
    R = simulate(SIGMA)
    a, n, g, rho_hat, pnorm, r, rho_t = R.T
    m = rho_hat > 0.05  # 极低信度时 eta 不稳定（与 Wang 等的门槛同理，这里放宽）
    eta = r / np.sqrt(np.clip(rho_hat, 1e-6, None))
    eta_t = r / np.sqrt(rho_t)
    print(f"\n### 噪声 sigma={SIGMA}：保留 {m.sum()}/{N_PERT} 个扰动 | 真实信度中位 {np.median(rho_t[m]):.2f}"
          f"（10%/90% {np.percentile(rho_t[m], 10):.2f}/{np.percentile(rho_t[m], 90):.2f}）"
          f" | rho_hat 与真实信度的 Spearman {spearman(rho_hat[m], rho_t[m]):.2f}")
    conf = {
        "C_norm（预测范数）": pnorm,
        "C_rho（实测信度）": rho_hat,
        "C_model（模型知识, oracle）": -g,
        "C_mix（范数+模型知识）": 0.5 * rank(pnorm) + 0.5 * rank(-g),
        "C_rand（随机）": RNG.normal(size=N_PERT),
    }
    print(f"{'置信度':<22}{'ρs(C,r)':>8}{'ρs(C,η̂)':>9}{'ρs(C,η真)':>10}{'偏(C,r|ρ̂)':>11}{'偏(C,r|ρ真)':>12}{'AUGRC(1-r)':>11}{'AUGRC(1-η̂)':>12}")
    for k, c in conf.items():
        print(f"{k:<22}{spearman(c[m], r[m]):>8.2f}{spearman(c[m], eta[m]):>9.2f}{spearman(c[m], eta_t[m]):>10.2f}"
              f"{partial_spearman(c[m], r[m], rho_hat[m]):>11.2f}{partial_spearman(c[m], r[m], rho_t[m]):>12.2f}"
              f"{augrc(c[m], 1 - r[m]):>11.3f}{augrc(c[m], 1 - eta[m]):>12.3f}")


if __name__ == "__main__":
    for SIGMA in [3.0, 1.0, 0.5]:
        report(SIGMA)
