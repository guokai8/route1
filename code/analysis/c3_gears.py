"""
c3_gears.py —— C3 用于深度模型：GEARS（K562，5 折交叉拟合预测）的保形误差上界与保形选择

有效性设计：GEARS 每折重训要约 100 分钟，不能每次划分都重训。所以只在**同一折的测试扰动内部**划分校准集 B 与测试集 T
（它们由同一个模型预测、都没参与训练，可交换 → 严格的分裂保形）。尺度模型 / ρ̃ / 分位数模型用其余 4 折的扰动拟合
（它们的误差来自别的折的模型，只作为固定的辅助函数，不影响有效性）。每折随机划分 B / T 多次，5 折合并报告。
特征（测量前可得）：log 细胞数、靶基因基线表达（不在 5,000 个基因里时为 NaN）、GO 注释数、GO 近邻信度 / 效应（近邻只在 P 中找）、
  跨细胞系先验（RPE1 / HepG2 / Jurkat，c3_data.xline_features）；模型侧：GEARS 不确定性、−NN 距离、预测范数
方法：SCP、NCP-model（模型侧）、NCP-xline（+ 先验）、Rob2/Rob3-xline（Γ-稳健）、Oracle-Mond（按实测 ρ̂ 三档，回顾参照）
选择（好预测 r > 0.3，FDR ≤ 0.2）：model / xline 的保形选择，plugin 对照
运行：.venv/bin/python -I -B code/analysis/c3_gears.py [每折重复次数] [gears_c2.py 的输出目录，默认 results/gears_k562]
  其他深度模型（如 scGPT，results/scgpt_k562）同样适用：gears_c2.py 把任意模型的 fold*_seed*.npz 当作"gears"列读入
"""
import pathlib
import sys
import warnings

import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import c3_bounds as c3  # noqa: E402
import c3_data as cd  # noqa: E402
import c3_select as cs  # noqa: E402
import k562_phase3_minimal as p3  # noqa: E402

warnings.filterwarnings("ignore")
ROOT = pathlib.Path(__file__).resolve().parents[2]
MODEL_F = ["gears_unc", "nn_gears", "norm_gears"]


def load(res_dir):
    df = pd.read_csv(res_dir / "per_target.csv")
    df = df[df.r_gears.notna() & df.rho.notna()].reset_index(drop=True)
    df["e"] = 1 - df.r_gears
    df["log_cells"] = np.log(df.n_cells)
    go = cd.go_sets(df.pert_gene)
    df["go_n"] = np.log1p([len(g) for g in go])
    b = np.load(ROOT / "data" / "gears_k562_local" / "obs_bundle.npz", allow_pickle=True)
    D = b["mean"].astype(np.float64) - b["ctrl"]
    idx = {c: i for i, c in enumerate(b["conds"].astype(str))}
    gi = {g: i for i, g in enumerate(b["genes"].astype(str))}
    eff = []
    for c, g in zip(df.cond, df.pert_gene):
        d = D[idx[c]].copy()
        if g in gi:
            d[gi[g]] = 0
        eff.append(np.log(np.linalg.norm(d)))
    df["log_eff"] = eff  # log 观测效应范数（去掉靶基因）
    xf = cd.xline_features(df.pert_gene.tolist(), cd.XLINE_SOURCES["k562"])
    return pd.concat([df, xf], axis=1), cd.go_jaccard(go), list(xf.columns)


def run_fold(rng, df, J, xcols, f):
    P = np.where(df.fold != f)[0]
    te = np.where(df.fold == f)[0]
    perm = rng.permutation(te)
    B, T = perm[: len(te) // 2], perm[len(te) // 2:]
    others = np.r_[B, T]
    F = {c: df[c].to_numpy(dtype=float) for c in ["e", "rho", "log_cells", "basal", "go_n", *MODEL_F, *xcols]}
    q = np.r_[P, others]
    S = J[np.ix_(q, P)].copy()
    S[np.arange(len(P)), np.arange(len(P))] = -np.inf
    for k, v in [("go_rho", df.rho.to_numpy()), ("go_eff", df.log_eff.to_numpy())]:
        F[k] = np.full(len(df), np.nan)
        F[k][q] = cd.knn_mean(S, v[P])
    X = lambda cols: np.column_stack([F[c] for c in cols])  # noqa: E731
    cf = lambda Xm, y, **kw: c3.crossfit_on_P(Xm, y, P, others, **kw)  # noqa: E731
    prior = ["log_cells", "basal", "go_n", "go_rho", "go_eff", *xcols]
    F["rho_t"] = cf(X(prior), F["rho"])
    e = F["e"]
    ups, sc = {"SCP": np.full(len(T), c3.scp_q(e[B]))}, {}
    for k, cols in {"NCP-model": MODEL_F, "NCP-xline": ["rho_t", *MODEL_F, *prior]}.items():
        s = np.exp(cf(X(cols), np.log(e + 1e-6)))
        sc[k] = s
        ups[k] = s[T] * c3.scp_q(e[B] / s[B])
    for g in c3.ROB_GAMMAS:
        s = sc["NCP-xline"]
        ups[f"Rob{g}-xline"] = s[T] * c3.robust_q(e[B] / s[B], g)
    s = sc["NCP-model"]
    edges = np.quantile(F["rho"][P], [1 / 3, 2 / 3])
    bB, bT = np.digitize(F["rho"][B], edges), np.digitize(F["rho"][T], edges)
    qm = {b: c3.scp_q((e[B] / s[B])[bB == b]) for b in range(3)}
    ups["Oracle-Mond"] = s[T] * np.array([qm[b] for b in bT])
    rb = np.digitize(F["rho"][T], np.quantile(df.rho, [1 / 3, 2 / 3]))
    res = {}
    for k, u in ups.items():
        cov = e[T] <= u
        res[k] = dict(n_cov=cov.sum(), n=len(cov), cov_t0=cov[rb == 0].mean() if (rb == 0).any() else np.nan,
                      width=np.median(u), info=np.mean(u < 0.8), augrc=p3.augrc(-u, e[T]))
    # 保形选择
    r = 1 - e
    good = r[T] > cs.C_GOOD
    for name, cols in {"model": MODEL_F, "xline": [*MODEL_F, *prior]}.items():
        mu = cf(X(cols), r)
        null_B = r[B] <= cs.C_GOOD
        for tag, sel in [("plugin", mu[T] > cs.C_GOOD), ("conf", cs.bh(cs.conformal_p(mu[B], null_B, mu[T]), cs.Q))]:
            n_sel = sel.sum()
            res[f"sel-{name}-{tag}"] = dict(fdp=(~good[sel]).mean() if n_sel else 0.0,
                                            power=(sel & good).sum() / max(good.sum(), 1), n_sel=n_sel)
    res["_r"] = np.corrcoef(F["rho_t"][T], F["rho"][T])[0, 1]
    return res


def main(reps=20, res_dir=ROOT / "results" / "gears_k562"):
    df, J, xcols = load(res_dir)
    print(f"{res_dir.name}（K562，5 折交叉拟合）：{len(df)} 个扰动；每折内 B / T 对半划分，每折 {reps} 次；α = {c3.ALPHA}")
    rng = np.random.default_rng(20261127)
    res = [run_fold(rng, df, J, xcols, f) for f in sorted(df.fold.unique()) for _ in range(reps)]
    print(f"测试集上 r(ρ̃, ρ̂) 中位 {np.median([x['_r'] for x in res]):.2f}\n")
    print(f"{'方法':<14}{'合并覆盖':>9}{'低ρ̂档':>8}{'上界中位':>9}{'有信息':>8}{'AUGRC':>8}")
    for k in ["SCP", "NCP-model", "NCP-xline", *[f"Rob{g}-xline" for g in c3.ROB_GAMMAS], "Oracle-Mond"]:
        v = {m: np.array([x[k][m] for x in res], float) for m in res[0][k]}
        print(f"{k:<14}{v['n_cov'].sum() / v['n'].sum():>9.3f}{np.nanmean(v['cov_t0']):>8.3f}{np.median(v['width']):>9.3f}"
              f"{v['info'].mean():>8.2f}{v['augrc'].mean():>8.3f}")
    print(f"\n保形选择（好预测 r > {cs.C_GOOD}，FDR ≤ {cs.Q}）")
    print(f"{'方法':<22}{'平均 FDP':>10}{'P(FDP>Q)':>10}{'功效':>8}{'选中数':>8}")
    for k in [k for k in res[0] if k.startswith("sel-")]:
        v = {m: np.array([x[k][m] for x in res], float) for m in res[0][k]}
        print(f"{k[4:]:<22}{v['fdp'].mean():>10.3f}{(v['fdp'] > cs.Q).mean():>10.2f}{v['power'].mean():>8.3f}{v['n_sel'].mean():>8.1f}")


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 20,
         pathlib.Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / "results" / "gears_k562")
