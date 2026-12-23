"""
c3_conformal_k562.py（第一版，已被 c3_k562.py 取代；存档以复现 results/c3_k562/v1_*.txt）
—— 阶段 4（C3）真实数据第一版：K562 essential 上逐扰动误差上界的保形方法比较

已知问题（第二版已修正）：预测来自 5 折交叉拟合，不是严格分裂；留出家族时模型在交叉拟合中见过同家族其他基因。

数据：results/k562_phase3/per_target.csv（k562_phase3_minimal.py 的 5 折交叉拟合预测，1,868 个靶基因）
误差：e = 1 − r（r = 预测 delta 与观测 delta 的 Pearson，去掉靶基因）；目标覆盖 90%（α = 0.1）
特征（看到响应之前就已知）
  log_cells  log 细胞数（实验设计量：计划测多少个细胞）
  basal      靶基因在对照中的表达
  go_n       log(1 + 靶基因的 GO 注释数)，"研究充分程度"的代理（没有下载 PubMed 计数）
  nn / norm / emb  模型侧：−NN 距离、预测范数、−嵌入新颖度（k562_phase3_minimal.py）
  ρ̃          用 (log_cells, basal, go_n) 回归实测信度 ρ̂；只在 A 集上拟合（A 内部 5 折交叉拟合，避免过拟合传给尺度模型）
             ρ̃-gene：不用细胞数的版本（部署到完全未测的扰动、细胞数也未定时）
方法（分裂保形：A 拟合 ρ̃ / 尺度模型 / 权重模型，B 校准，T 测试；所有方法都在 T 的同一半 T2 上评估）
  SCP          分数 = e
  NCP-model    分数 = e / σ(nn, norm, emb)                 只用模型侧置信度
  NCP-full     分数 = e / σ(ρ̃, nn, norm, emb, go_n)
  NCP-gene     同上，ρ̃ 换成 ρ̃-gene
  WCP          NCP-full 分数 + 似然比权重（逻辑回归区分 A 与 T1，按 99% 分位截断；Tibshirani 2019）
  Mondrian     NCP-full 分数，按 ρ̃ 三档分别校准
  NCP-oracle   σ 中用实测 ρ̂ 代替 ρ̃（诊断上限，部署时拿不到）
移位
  random       A 600 / B 600 / T 600
  tilt_rho     测试偏向实测信度低的扰动（只部分能被 ρ̃ 看见 → 接近"隐藏移位"）
  tilt_study   测试偏向 GO 注释少的基因
  family       整个 GO 家族留出（40–150 个靶基因、彼此 Jaccard < 0.2 的 20 个 GO 项），汇总所有家族的覆盖
运行（在 route1/ 下）：.venv/bin/python -I -B code/archive/c3_conformal_k562_v1.py [linear|mean] [重复次数]
"""
import pathlib
import pickle
import sys
import warnings

import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import KFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code"))
import pertceil as pc  # noqa: E402

warnings.filterwarnings("ignore")
ALPHA = 0.1
N_A, N_B, N_T_RANDOM, N_T_TILT = 600, 600, 600, 400
METHODS = ["SCP", "NCP-model", "NCP-full", "NCP-gene", "WCP", "Mondrian", "NCP-oracle"]
RHO_FEATS, RHO_FEATS_GENE = ["log_cells", "basal", "go_n"], ["basal", "go_n"]


def load(model: str):
    df = pd.read_csv(ROOT / "results" / "k562_phase3" / "per_target.csv")
    g2go = pickle.load(open(ROOT / "data" / "gears_local" / "gene2go_all.pkl", "rb"))
    df["e"] = 1 - df[f"r_{model}"]
    df = df[df.e.notna() & df.rho.notna()].reset_index(drop=True)
    df["log_cells"] = np.log(df.n_cells)
    df["go_n"] = np.log1p([len(g2go.get(t, ())) for t in df.target])
    df["nn"], df["norm"] = df[f"nn_{model}"], df[f"norm_{model}"]
    go = [set(g2go.get(t, ())) for t in df.target]
    return df, go


def pick_families(go, n_fam=20, lo=40, hi=150, seed=0):
    """选彼此重叠小的 GO 项作为留出家族。返回 [(GO 编号, 成员下标数组)]。"""
    members = {}
    for i, terms in enumerate(go):
        for t in terms:
            members.setdefault(t, []).append(i)
    # 按 GO 编号排序：集合的遍历顺序随进程的字符串哈希种子变化，不排序则每次选出的家族不同
    cand = sorted((t, np.array(v)) for t, v in members.items() if lo <= len(v) <= hi)
    rng = np.random.default_rng(seed)
    out = []
    for j in rng.permutation(len(cand)):
        t, v = cand[j]
        if all(len(np.intersect1d(v, u)) / len(np.union1d(v, u)) < 0.2 for _, u in out):
            out.append((t, v))
        if len(out) == n_fam:
            break
    return out


def gbm():
    return HistGradientBoostingRegressor(max_depth=3, max_iter=200, learning_rate=0.05, random_state=0)


def fit_rho_tilde(df, A, feats):
    """A 内部 5 折交叉拟合给出 A 自身的 ρ̃；用全部 A 拟合的模型给出其余扰动的 ρ̃。"""
    X, y = df[feats].to_numpy(), df.rho.to_numpy()
    out = gbm().fit(X[A], y[A]).predict(X)
    for tr, te in KFold(5, shuffle=True, random_state=0).split(A):
        out[A[te]] = gbm().fit(X[A[tr]], y[A[tr]]).predict(X[A[te]])
    return out


def scp_q(scores, alpha=ALPHA):
    n = len(scores)
    k = int(np.ceil((n + 1) * (1 - alpha)))
    return np.inf if k > n else float(np.sort(scores)[k - 1])


def tilt_sample(rng, pool, w, n):
    p = w[pool] / w[pool].sum()
    return rng.choice(pool, n, replace=False, p=p)


def split(rng, df, kind, fam_idx=None):
    idx = np.arange(len(df))
    if kind == "random":
        T = rng.choice(idx, N_T_RANDOM, replace=False)
    elif kind == "family":
        T = fam_idx
    else:
        z = df.rho if kind == "tilt_rho" else df.go_n
        z = ((z - z.mean()) / z.std()).to_numpy()
        T = tilt_sample(rng, idx, np.exp(-1.2 * z), N_T_TILT)
        AB = tilt_sample(rng, np.setdiff1d(idx, T), np.exp(0.6 * z), N_A + N_B)
        return AB[:N_A], AB[N_A:], T
    AB = rng.choice(np.setdiff1d(idx, T), N_A + N_B, replace=False)
    return AB[:N_A], AB[N_A:], T


def run_one(rng, df, kind, fam_idx=None):
    A, B, T = split(rng, df, kind, fam_idx)
    d = df.copy()
    d["rho_t"] = fit_rho_tilde(d, A, RHO_FEATS)
    d["rho_t_gene"] = fit_rho_tilde(d, A, RHO_FEATS_GENE)
    e = d.e.to_numpy()
    feats = {"NCP-model": ["nn", "norm", "emb"],
             "NCP-full": ["rho_t", "nn", "norm", "emb", "go_n"],
             "NCP-gene": ["rho_t_gene", "nn", "norm", "emb", "go_n"],
             "NCP-oracle": ["rho", "nn", "norm", "emb", "go_n"]}
    ups, scale = {"SCP": np.full(len(T), scp_q(e[B]))}, {}
    for k, f in feats.items():
        X = d[f].to_numpy()
        m = pc.NormalizedConformal(alpha=ALPHA).fit_scale(X[A], e[A])
        scale[k] = (m.scale(X[B]), m.scale(X[T]))
        ups[k] = scale[k][1] * scp_q(e[B] / scale[k][0])
    # WCP：权重模型 = A vs T1（NCP-full 的特征），在 B 与 T 上应用，按 99% 分位截断；只在 T2 上评估
    perm = rng.permutation(len(T))
    T1, T2 = perm[: len(T) // 2], perm[len(T) // 2:]
    Xf = d[feats["NCP-full"]].to_numpy()
    clf = make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=2000))
    clf.fit(np.vstack([Xf[A], Xf[T][T1]]), np.r_[np.zeros(len(A)), np.ones(len(T1))])

    def w(Xq):
        p = np.clip(clf.predict_proba(Xq)[:, 1], 1e-4, 1 - 1e-4)
        return p / (1 - p) * len(A) / len(T1)
    wB, wT = w(Xf[B]), w(Xf[T])
    cap = np.quantile(np.r_[wB, wT], 0.99)
    wB, wT = np.minimum(wB, cap), np.minimum(wT, cap)
    sB, sT = scale["NCP-full"]
    ups["WCP"] = pc.weighted_conformal_upper(e[B] / sB, wB, wT, sT, alpha=ALPHA)
    # Mondrian：ρ̃ 三档（档界取 A 的分位数）
    edges = np.quantile(d.rho_t.to_numpy()[A], [1 / 3, 2 / 3])
    bB, bT = np.digitize(d.rho_t.to_numpy()[B], edges), np.digitize(d.rho_t.to_numpy()[T], edges)
    qm = {b: scp_q((e[B] / sB)[bB == b]) for b in range(3)}
    ups["Mondrian"] = sT * np.array([qm[b] for b in bT])
    # 评估：T2；子组 = 全体扰动上实测 ρ̂ 的三分位（固定档界，各次可比）
    ev = T[T2]
    rho_b = np.digitize(d.rho.to_numpy()[ev], np.quantile(d.rho, [1 / 3, 2 / 3]))
    res = {}
    for k in METHODS:
        u = ups[k][T2]
        cov = e[ev] <= u
        fin = np.isfinite(u)
        res[k] = dict(cov=cov.mean(), n_cov=cov.sum(), n=len(cov),
                      low_rho=cov[rho_b == 0].mean() if (rho_b == 0).any() else np.nan,
                      high_rho=cov[rho_b == 2].mean() if (rho_b == 2).any() else np.nan,
                      width=np.median(u[fin]) if fin.any() else np.inf, inf=1 - fin.mean())
    res["_ess"] = wB.sum() ** 2 / (wB ** 2).sum()
    res["_rho_t_r"] = np.corrcoef(d.rho_t.to_numpy()[T], d.rho.to_numpy()[T])[0, 1]
    res["_rho_t_gene_r"] = np.corrcoef(d.rho_t_gene.to_numpy()[T], d.rho.to_numpy()[T])[0, 1]
    return res


def report(kind, res, n_B):
    ess = np.median([r["_ess"] for r in res])
    rt = np.median([r["_rho_t_r"] for r in res])
    rg = np.median([r["_rho_t_gene_r"] for r in res])
    print(f"\n### 移位 = {kind}（{len(res)} 次；WCP 的 Kish ESS 中位 {ess:.0f}/{n_B}；测试集上 r(ρ̃, ρ̂) = {rt:.2f}，"
          f"r(ρ̃-gene, ρ̂) = {rg:.2f}）")
    print(f"{'方法':<12}{'边际覆盖':>9}{'(sd)':>7}{'合并覆盖 [95% CI]':>22}{'低ρ̂档':>8}{'高ρ̂档':>8}{'上界中位':>9}{'∞比例':>7}")
    from scipy.stats import beta
    for k in METHODS:
        v = {m: np.array([r[k][m] for r in res], float) for m in res[0][k]}
        x, n = v["n_cov"].sum(), v["n"].sum()
        lo, hi = beta.ppf(0.025, x, n - x + 1), beta.ppf(0.975, x + 1, n - x)  # Clopper–Pearson；各次有重叠，偏窄
        print(f"{k:<12}{v['cov'].mean():>9.3f}{v['cov'].std():>7.3f}{x / n:>10.3f} [{lo:.3f}, {hi:.3f}]"
              f"{np.nanmean(v['low_rho']):>8.3f}{np.nanmean(v['high_rho']):>8.3f}{np.median(v['width']):>9.3f}"
              f"{v['inf'].mean():>7.2f}")


def main(model="linear", reps=50):
    df, go = load(model)
    print(f"模型 {model}：{len(df)} 个靶基因；e = 1 − r 中位 {df.e.median():.3f}；α = {ALPHA}（目标覆盖 0.90）")
    rng = np.random.default_rng(20261123)
    for kind in ["random", "tilt_rho", "tilt_study"]:
        report(kind, [run_one(rng, df, kind) for _ in range(reps)], N_B)
    fams = pick_families(go)
    print(f"\n留出家族：{len(fams)} 个 GO 项，成员数 {[len(v) for _, v in fams]}")
    print("GO 编号：", " ".join(t for t, _ in fams))
    report("family", [run_one(rng, df, "family", v) for _, v in fams], N_B)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "linear", int(sys.argv[2]) if len(sys.argv) > 2 else 50)
