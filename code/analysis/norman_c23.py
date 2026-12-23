"""
norman_c23.py —— Norman 2019（CRISPRa，单基因 + 双基因组合）上的 C2 / C3：信度与准确度、保形误差上界、保形选择。

数据：data/norman2019/norman_agg.npz（scPerturb 版按构建体聚合，log1p CP10K，GEARS 的 5,041 个基因），folds.json（random / gene）
观测：每个扰动的伪 bulk 响应 = 扰动细胞均值 − 全部对照细胞均值；随机对半信度 ρ̂（Spearman–Brown）；评估时去掉被扰动基因
模型（5 折交叉拟合，与 folds.json 相同的划分）
  mean     训练扰动响应的均值
  additive 组合 = 训练集中两个单基因响应之和（不在训练集中的单基因用训练单基因的均值代替）；单基因 = 训练单基因均值
           （不知道单基因本身时只能退到均值）——这是组合扰动预测中常用的强基线（Ahlmann-Eltze 2025）
  linear   Ahlmann-Eltze 线性模型（k562_phase3_minimal.fit_linear；扰动嵌入 = 被扰动基因在基因 PCA 嵌入中的行，组合取两行之和；
           被扰动基因不在读出基因中时嵌入为 0）
  gears    data/norman2019/gears/<design>/fold*_seed0.npz（若存在）
误差 e = 1 − r。C3 用折内设计（同 c3_gears.py）：每折测试扰动对半分 B / T，尺度 / 先验模型在其余各折上拟合（它们的误差
  来自别的折的模型，只作为固定的辅助函数），每折重复 REPS 次。
特征（测量前可得）
  设计：log 细胞数、是否组合、被扰动基因的对照表达（组合取两者均值）、GO 注释数
  模型侧：−NN 距离（预测与训练观测响应的最大余弦相似）、预测范数
  组成先验（本项目对组合扰动的先验，代替跨细胞系先验）：组成单基因在训练集中的实测信度 / 效应 / 模型误差
    （组合取两者的均值与最小值；单基因自己或组成基因不在训练集中时为缺失）；以及 GO 近邻的实测信度 / 效应
方法：SCP、NCP-model、NCP-design、NCP-comp（+ 组成先验与 GO 近邻）、Rob2-comp、Oracle-Mond（实测 ρ̂ 三档）
  Pool-*：跨折合并校准（敏感性分析）——校准集 = 训练池 P 本身（误差来自各自折的模型，尺度用 P 内交叉拟合值），n ≈ 190 而不是 B 的约 23；
         P 的预测模型见过测试折，因此没有有限样本保证，只看经验覆盖
消融（第 4 个参数）：norel 去掉信度类先验（c_rho、c_rho_min、go_rho 与预测信度 ρ̃）；noeff 去掉效应类（c_eff、go_eff）；noerr 去掉组成误差 c_err
选择：好预测 r > 训练池 r 中位（相对阈值，同正文）；model / comp 的保形选择，FDR ≤ 0.2
运行：.venv/bin/python -I -B code/analysis/norman_c23.py [random|gene] [每折重复，默认 20] [模型 mean|additive|linear|gears，默认 linear] [消融 none|norel|noeff|noerr]
输出：results/norman/c23_<design>_<model>[_<消融>].txt、per_target_<design>.csv
"""
import json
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
NDIR = ROOT / "data" / "norman2019"
OUT = ROOT / "results" / "norman"
SEED = 20261202
MODEL_F = ["nn", "norm"]
DESIGN_F = ["log_cells", "combo", "basal", "go_n"]
ABLATE = {"none": [], "norel": ["c_rho", "c_rho_min", "go_rho", "rho_t"], "noeff": ["c_eff", "go_eff"], "noerr": ["c_err"]}


def observe():
    """每个扰动的响应、两半、信度、细胞数；读出基因；对照基线。"""
    z = np.load(NDIR / "norman_agg.npz")
    S, N, pert, genes = z["S"].astype(float), z["N"], z["perturbation"], z["genes"]
    Xc, r = z["Xc"].astype(float), z["ctrl_r"]
    ctrl, c0, c1 = Xc.mean(0), Xc[r == 0].mean(0), Xc[r == 1].mean(0)
    names = sorted({"_".join(sorted(p.split("_"))) for p in pert if p != "control"})
    canon = np.array(["_".join(sorted(p.split("_"))) for p in pert])
    D, H0, H1, n = [], [], [], []
    for p in names:
        ks = np.where(canon == p)[0]
        s, m = S[ks].sum(0), N[ks].sum(0)
        D.append(s.sum(0) / m.sum() - ctrl)
        H0.append(s[0] / m[0] - c0)
        H1.append(s[1] / m[1] - c1)
        n.append(int(m.sum()))
    gi = {g: i for i, g in enumerate(genes)}
    mask = np.ones((len(names), len(genes)), bool)
    for i, p in enumerate(names):
        for g in p.split("_"):
            if g in gi:
                mask[i, gi[g]] = False
    df = pd.DataFrame(dict(pert=names, n_cells=n, combo=["_" in p for p in names]))
    df["rho"] = p3.sb(p3.rowcorr(np.array(H0), np.array(H1), mask))
    df["log_cells"] = np.log(df.n_cells)
    D = np.array(D)
    df["log_eff"] = np.log(np.linalg.norm(np.where(mask, D, 0), axis=1))
    df["basal"] = [np.mean([ctrl[gi[g]] for g in p.split("_") if g in gi]) if any(g in gi for g in p.split("_")) else np.nan
                   for p in names]
    go = cd.go_sets([g for p in names for g in p.split("_")])
    gsets, k = [], 0
    for p in names:
        m = len(p.split("_"))
        gsets.append(frozenset().union(*go[k:k + m]))
        k += m
    df["go_n"] = np.log1p([len(s) for s in gsets])
    return df, D, mask, genes, ctrl, cd.go_jaccard(tuple(gsets))


def fit_models(df, D, mask, genes, ctrl, folds, design):
    """5 折交叉拟合预测（mean / additive / linear / gears），以及模型侧特征。"""
    n, G = D.shape
    idx = {p: i for i, p in enumerate(df.pert)}
    gi = {g: i for i, g in enumerate(genes)}
    pred = {m: np.full((n, G), np.nan) for m in ("mean", "additive", "linear", "gears")}
    nn = {m: np.full(n, np.nan) for m in pred}
    mu_tr = np.full((n, G), np.nan)  # 每个扰动所在折的训练集平均响应（预测范数相对于它计算）
    fold = np.full(n, -1)
    gdir = NDIR / "gears" / design
    for f, v in folds.items():
        te = np.array([idx[p] for p in v["test"]])
        tr = np.array([idx[p] for p in v["train"] + v["val"]])  # 线性 / 加性模型用训练 + 验证（GEARS 用验证选模型）
        fold[te] = int(f)
        mu = D[tr].mean(0)
        mu_tr[te] = mu
        pred["mean"][te] = mu
        singles = {df.pert[i]: D[i] for i in tr if not df.combo[i]}
        smu = np.mean(list(singles.values()), axis=0) if singles else mu
        for i in te:
            gs = df.pert[i].split("_")
            pred["additive"][i] = sum(singles.get(g, smu) for g in gs) if len(gs) == 2 else smu
        # 线性模型：扰动嵌入 = 被扰动基因（组合取两行之和）在基因嵌入中的行
        G_, W, b = _fit_linear_combo(D[tr], [[gi[g] for g in df.pert[i].split("_") if g in gi] for i in tr], ctrl)
        for i in te:
            e = G_[[gi[g] for g in df.pert[i].split("_") if g in gi]].sum(0) if any(g in gi for g in df.pert[i].split("_")) \
                else np.zeros(G_.shape[1])
            pred["linear"][i] = G_ @ W @ e + b
        fp = gdir / f"fold{f}_seed0.npz"
        if fp.exists():
            z = np.load(fp)
            gg = {g: k for k, g in enumerate(z["genes"].astype(str))}
            cols = np.array([gg.get(g, -1) for g in genes])
            for c, p in zip(z["conds"].astype(str), z["pred"].astype(float)):
                i = idx[c]
                pred["gears"][i] = np.where(cols >= 0, p[np.maximum(cols, 0)], np.nan) - ctrl
            df.loc[[idx[c] for c in z["conds"].astype(str)], "gears_unc"] = z["unc"]
        Dn = D[tr] / np.linalg.norm(D[tr], axis=1, keepdims=True)
        for m in pred:
            P = pred[m][te]
            ok = np.isfinite(P).all(1)
            if ok.any():
                Pn = P[ok] / np.linalg.norm(P[ok], axis=1, keepdims=True)
                nn[m][te[ok]] = (Pn @ Dn.T).max(1)
    df["fold"] = fold
    for m in pred:
        ok = np.isfinite(pred[m]).all(1)
        r = np.full(n, np.nan)
        r[ok] = p3.rowcorr(pred[m][ok], D[ok], mask[ok])
        df[f"r_{m}"] = r
        df[f"nn_{m}"] = nn[m]
        df[f"norm_{m}"] = np.where(ok, np.linalg.norm(np.where(mask, np.nan_to_num(pred[m] - mu_tr), 0), axis=1), np.nan)
    return df


def _fit_linear_combo(Ytr, pert_genes, baseline, K=p3.K, LAM=p3.LAM):
    """Ahlmann-Eltze 线性模型（同 k562_phase3_minimal.fit_linear），扰动嵌入 = 被扰动基因嵌入之和（组合为两行之和）。"""
    Y = np.vstack([Ytr, np.zeros(Ytr.shape[1])]).T
    X = Y + baseline[:, None]
    Xc = X - X.mean(0, keepdims=True)
    U, s, _ = np.linalg.svd(Xc, full_matrices=False)
    G = U[:, :K] * s[:K]
    B = np.vstack([G[g].sum(0) if g else np.zeros(K) for g in pert_genes] + [np.zeros(K)])
    center = Y.mean(1)
    A = np.linalg.solve(G.T @ G + LAM * np.eye(K), G.T @ (Y - center[:, None]) @ B)
    W = np.linalg.solve(B.T @ B + LAM * np.eye(K), A.T).T
    return G, W, center


def comp_priors(df, P):
    """组成先验：组成单基因在训练池 P 中的实测信度 / 效应 / 模型误差（组合：均值与最小值；单基因：自身不在 P 中 → 缺失）。"""
    single_in_P = {df.pert[i]: i for i in P if not df.combo[i]}
    out = {k: np.full(len(df), np.nan) for k in ["c_rho", "c_rho_min", "c_eff", "c_err", "c_seen"]}
    for i, p in enumerate(df.pert):
        gs = p.split("_")
        ks = [single_in_P[g] for g in gs if g in single_in_P and single_in_P[g] != i]
        out["c_seen"][i] = len(ks)
        if ks:
            out["c_rho"][i] = df.rho.to_numpy()[ks].mean()
            out["c_rho_min"][i] = df.rho.to_numpy()[ks].min()
            out["c_eff"][i] = df.log_eff.to_numpy()[ks].mean()
            out["c_err"][i] = df.e.to_numpy()[ks].mean()
    return out


def run_fold(rng, df, J, f, ablate="none"):
    P = np.where((df.fold != f) & df.e.notna())[0]
    te = rng.permutation(np.where((df.fold == f) & df.e.notna())[0])
    B, T = te[: len(te) // 2], te[len(te) // 2:]
    others = np.r_[B, T]
    F = {c: df[c].to_numpy(dtype=float) for c in ["e", "rho", *DESIGN_F, *MODEL_F]}
    F.update(comp_priors(df, P))
    q = np.r_[P, others]
    Sm = J[np.ix_(q, P)].copy()
    Sm[np.arange(len(P)), np.arange(len(P))] = -np.inf
    for k, v in [("go_rho", df.rho.to_numpy()), ("go_eff", df.log_eff.to_numpy())]:
        F[k] = np.full(len(df), np.nan)
        F[k][q] = cd.knn_mean(Sm, v[P], k=10)
    X = lambda cols: np.column_stack([F[c] for c in cols])  # noqa: E731
    cf = lambda Xm, y, **kw: c3.crossfit_on_P(Xm, y, P, others, **kw)  # noqa: E731
    drop = ABLATE[ablate]
    comp = [c for c in [*DESIGN_F, "go_rho", "go_eff", "c_rho", "c_rho_min", "c_eff", "c_err", "c_seen"] if c not in drop]
    F["rho_t_design"] = cf(X(DESIGN_F), F["rho"])
    F["rho_t"] = cf(X(comp), F["rho"])
    rt = [] if "rho_t" in drop else ["rho_t"]
    e = F["e"]
    ups, sc = {"SCP": np.full(len(T), c3.scp_q(e[B]))}, {}
    for k, cols in {"NCP-model": MODEL_F, "NCP-design": ["rho_t_design", *MODEL_F, *DESIGN_F],
                    "NCP-comp": [*rt, *MODEL_F, *comp]}.items():
        s = np.exp(cf(X(cols), np.log(e + 1e-6)))
        sc[k] = s
        ups[k] = s[T] * c3.scp_q(e[B] / s[B])
    ups["Rob2-comp"] = sc["NCP-comp"][T] * c3.robust_q(e[B] / sc["NCP-comp"][B], 2)
    s = sc["NCP-model"]
    edges = np.quantile(F["rho"][P], [1 / 3, 2 / 3])
    bB, bT = np.digitize(F["rho"][B], edges), np.digitize(F["rho"][T], edges)
    qm = {b: c3.scp_q((e[B] / s[B])[bB == b]) for b in range(3)}
    ups["Oracle-Mond"] = s[T] * np.array([qm[b] for b in bT])
    # 跨折合并校准（敏感性分析）：校准集 = P（尺度为 P 内交叉拟合值）
    sp = sc["NCP-comp"]
    ups["Pool-SCP"] = np.full(len(T), c3.scp_q(e[P]))
    ups["Pool-NCP-comp"] = sp[T] * c3.scp_q(e[P] / sp[P])
    ups["Pool-Rob2-comp"] = sp[T] * c3.robust_q(e[P] / sp[P], 2)
    bP = np.digitize(F["rho"][P], edges)
    qp = {b: c3.scp_q((e[P] / s[P])[bP == b]) for b in range(3)}
    ups["Pool-Oracle-Mond"] = s[T] * np.array([qp[b] for b in bT])
    rb = np.digitize(F["rho"][T], np.quantile(df.rho[df.e.notna()], [1 / 3, 2 / 3]))
    res = {}
    for k, u in ups.items():
        cov = e[T] <= u
        res[k] = dict(n_cov=cov.sum(), n=len(cov), cov_t0=cov[rb == 0].mean() if (rb == 0).any() else np.nan,
                      n_t0=(rb == 0).sum(), width=np.median(u), info=np.mean(u < 0.8), augrc=p3.augrc(-u, e[T]))
    r = 1 - e
    thr = float(np.median(r[P]))
    good = r[T] > thr
    for name, cols in {"model": MODEL_F, "comp": [*MODEL_F, *comp]}.items():
        mu = cf(X(cols), r)
        sel = cs.bh(cs.conformal_p(mu[B], r[B] <= thr, mu[T]), cs.Q)
        res[f"sel-{name}"] = dict(fdp=(~good[sel]).mean() if sel.any() else 0.0, power=(sel & good).sum() / max(good.sum(), 1),
                                  n_sel=sel.sum())
    res["_r"] = np.corrcoef(F["rho_t"][T], F["rho"][T])[0, 1]
    res["_r_design"] = np.corrcoef(F["rho_t_design"][T], F["rho"][T])[0, 1]
    return res


def main(design="random", reps=20, model="linear", ablate="none"):
    OUT.mkdir(parents=True, exist_ok=True)
    folds = json.loads((NDIR / "folds.json").read_text())[design]
    df, D, mask, genes, ctrl, J = observe()
    df = fit_models(df, D, mask, genes, ctrl, folds, design)
    df.to_csv(OUT / f"per_target_{design}.csv", index=False)
    lines = [f"Norman 2019，划分 {design}：{len(df)} 个扰动（单基因 {(~df.combo).sum()}，组合 {df.combo.sum()}）；"
             f"ρ̂ 中位 {df.rho.median():.3f}，四分位 [{df.rho.quantile(.25):.3f}, {df.rho.quantile(.75):.3f}]"]
    from scipy.stats import spearmanr
    lines.append(f"{'模型':<10}{'n':>5}{'r 中位':>8}{'单基因':>8}{'组合':>8}{'ρs(r, ρ̂)':>11}{'ρs(r, log 效应)':>16}")
    for m in ("mean", "additive", "linear", "gears"):
        s = df[df[f"r_{m}"].notna()]
        if len(s):
            lines.append(f"{m:<10}{len(s):>5}{s[f'r_{m}'].median():>8.3f}{s[~s.combo][f'r_{m}'].median():>8.3f}"
                         f"{s[s.combo][f'r_{m}'].median():>8.3f}{spearmanr(s[f'r_{m}'], s.rho)[0]:>11.2f}"
                         f"{spearmanr(s[f'r_{m}'], s.log_eff)[0]:>16.2f}")
    df["e"] = 1 - df[f"r_{model}"]
    for k in MODEL_F:
        df[k] = df[f"{k}_{model}"]
    rng = np.random.default_rng(SEED)
    res = [run_fold(rng, df, J, f, ablate) for f in sorted(set(df.fold) - {-1}) for _ in range(reps)]
    lines.append(f"\nC3（模型 {model}；消融 {ablate}；每折内 B / T 对半，每折 {reps} 次；α = {c3.ALPHA}）：r(ρ̃, ρ̂) 设计 {np.nanmedian([x['_r_design'] for x in res]):.2f}，"
                 f"组成先验 {np.nanmedian([x['_r'] for x in res]):.2f}")
    lines.append(f"{'方法':<14}{'合并覆盖':>9}{'低ρ̂档':>8}{'上界中位':>9}{'有信息':>8}{'AUGRC':>8}")
    for k in ["SCP", "NCP-model", "NCP-design", "NCP-comp", "Rob2-comp", "Oracle-Mond",
              "Pool-SCP", "Pool-NCP-comp", "Pool-Rob2-comp", "Pool-Oracle-Mond"]:
        v = {m: np.array([x[k][m] for x in res], float) for m in res[0][k]}
        low = np.nansum(v["cov_t0"] * v["n_t0"]) / v["n_t0"].sum()
        lines.append(f"{k:<14}{v['n_cov'].sum() / v['n'].sum():>9.3f}{low:>8.3f}{np.median(v['width']):>9.3f}"
                     f"{v['info'].mean():>8.2f}{v['augrc'].mean():>8.3f}")
    lines.append(f"\n保形选择（好预测 r > 训练池中位，FDR ≤ {cs.Q}）")
    for k in ["sel-model", "sel-comp"]:
        v = {m: np.array([x[k][m] for x in res], float) for m in res[0][k]}
        lines.append(f"{k[4:]:<10} 平均 FDP {v['fdp'].mean():.3f}  功效 {v['power'].mean():.3f}  选中 {v['n_sel'].mean():.1f}")
    txt = "\n".join(lines)
    print(txt)
    (OUT / f"c23_{design}_{model}{'' if ablate == 'none' else '_' + ablate}.txt").write_text(txt + "\n")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "random", int(sys.argv[2]) if len(sys.argv) > 2 else 20,
         sys.argv[3] if len(sys.argv) > 3 else "linear", sys.argv[4] if len(sys.argv) > 4 else "none")
