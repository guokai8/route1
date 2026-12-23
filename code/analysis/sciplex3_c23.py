"""
sciplex3_c23.py —— sci-Plex3（化学扰动，A549 / K562 / MCF7，24 h）上的 C2 / C3。

单位：条件 c = (细胞系, 化合物, 剂量)，有两个重复培养孔。观测响应 D = 两孔响应的平均（sciplex3_c1.py 的 responses.npz）。
信度：ρ̂_rep = Spearman–Brown(两孔响应的相关)——两孔不共享培养孔，因此不含孔效应（sciplex3_c1：随机对半信度
     中位 0.28 而两孔相关 0.05，vehicle 伪扰动的随机对半信度 0.28，说明随机对半主要反映孔效应）；对照报告随机对半 ρ̂_half。
模型（按化合物 5 折交叉拟合：测试化合物在训练中从未出现）
  mean    同细胞系、同剂量训练条件的平均响应
  target  同细胞系、同剂量、同靶点（无则同 pathway_level_2，再无则 mean）训练化合物的平均响应
  xline   同化合物、同剂量在另外两个细胞系的观测响应的平均（"迁移到新细胞系"：其他细胞系已测）
误差 e = 1 − r（r = 预测与观测的 Pearson 相关）。
C3（折内设计，同 norman_c23）：每折测试化合物对半分 B / T（按化合物分组，同一化合物的全部细胞系 × 剂量在同一侧）；
  尺度 / 先验模型在其余各折上拟合（crossfit_on_P）。
  测量前特征
    设计：log 细胞数、log 剂量、细胞系
    剂量先验：同化合物、同细胞系其他剂量的 ρ̂_rep 与 log 效应（同一化合物组内）
    跨细胞系先验：同化合物、同剂量另外两个细胞系的 ρ̂_rep、log 效应
    注释先验：同靶点训练化合物（同细胞系、剂量）的平均 ρ̂_rep、log 效应
  模型侧：−NN 距离、预测范数
方法：SCP、NCP-model、NCP-design、NCP-prior（+ 剂量与注释先验）、NCP-xline（+ 跨细胞系先验）、Rob2-xline、Oracle-Mond
选择：好预测 r > 训练池 r 中位；model / xline 特征的保形选择，FDR ≤ 0.2
运行：.venv/bin/python -I -B code/analysis/sciplex3_c23.py [mean|target|xline] [每折重复，默认 20]
输出：results/sciplex3/c23_<model>.txt、per_condition.csv
"""
import pathlib
import sys
import warnings

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import c3_bounds as c3  # noqa: E402
import c3_select as cs  # noqa: E402
import k562_phase3_minimal as p3  # noqa: E402

warnings.filterwarnings("ignore")
ROOT = pathlib.Path(__file__).resolve().parents[2]
RES = ROOT / "results" / "sciplex3"
SEED, K = 20261202, 5
MODEL_F = ["nn", "norm"]
DESIGN_F = ["log_cells", "log_dose", "line_A549", "line_K562"]
PRIOR_F = ["d_rho", "d_eff", "t_rho", "t_eff"]
XLINE_F = ["x_rho", "x_rho_min", "x_eff"]


def corr_rows(A, B):
    return p3.rowcorr(A, B, np.ones(A.shape, bool))


def observe():
    U = pd.read_csv(RES / "units.csv")
    z = np.load(RES / "responses.npz")
    R = z["R"].astype(np.float64)
    drug = (U.dose > 0).to_numpy()
    U, R = U[drug].reset_index(drop=True), R[drug]
    rows, D, R1, R2 = [], [], [], []
    for (l, p, dz), g in U.groupby(["cell_line", "perturbation", "dose"]):
        if len(g) != 2:
            continue
        i, j = g.index
        rows.append(dict(cell_line=l, perturbation=p, dose=dz, n_cells=int(g.n_cells.sum()), rho_half=g.rho.mean()))
        D.append((R[i] + R[j]) / 2)
        R1.append(R[i])
        R2.append(R[j])
    df = pd.DataFrame(rows)
    D, R1, R2 = np.array(D), np.array(R1), np.array(R2)
    df["rho"] = p3.sb(corr_rows(R1, R2))
    df["log_eff"] = np.log(np.linalg.norm(D, axis=1))
    df["log_cells"] = np.log(df.n_cells)
    df["log_dose"] = np.log10(df.dose)
    for l in ("A549", "K562"):
        df[f"line_{l}"] = (df.cell_line == l).astype(float)
    ann = pd.read_csv(ROOT / "data" / "sciplex3" / "drug_annot.csv").set_index("perturbation")
    df["target"] = df.perturbation.map(ann.target)
    df["path2"] = df.perturbation.map(ann.pathway_level_2)
    return df, D


def fit_models(df, D):
    drugs = np.array(sorted(df.perturbation.unique()))
    f_of = dict(zip(np.random.default_rng(SEED).permutation(drugs), np.arange(len(drugs)) % K))
    df["fold"] = df.perturbation.map(f_of)
    n, G = D.shape
    pred = {m: np.full((n, G), np.nan) for m in ("mean", "target", "xline")}
    nn = {m: np.full(n, np.nan) for m in pred}
    mu_tr = np.zeros((n, G))
    key = df.cell_line + "|" + df.dose.astype(str)
    for f in range(K):
        te, tr = np.where(df.fold == f)[0], np.where(df.fold != f)[0]
        for k in key.iloc[te].unique():
            tk = tr[key.iloc[tr].to_numpy() == k]
            mu = D[tk].mean(0)
            for i in te[key.iloc[te].to_numpy() == k]:
                mu_tr[i] = mu
                pred["mean"][i] = mu
                for col in ("target", "path2"):
                    s = tk[df[col].iloc[tk].to_numpy() == df[col].iloc[i]]
                    if len(s):
                        pred["target"][i] = D[s].mean(0)
                        break
                else:
                    pred["target"][i] = mu
        for i in te:  # 跨细胞系：同化合物同剂量的另外两个细胞系
            o = np.where((df.perturbation == df.perturbation[i]) & (df.dose == df.dose[i]) & (df.cell_line != df.cell_line[i]))[0]
            if len(o):
                pred["xline"][i] = D[o].mean(0)
        Dn = D[tr] / np.linalg.norm(D[tr], axis=1, keepdims=True)
        for m in pred:
            P = pred[m][te]
            ok = np.isfinite(P).all(1)
            Pn = P[ok] / np.linalg.norm(P[ok], axis=1, keepdims=True)
            nn[m][te[ok]] = (Pn @ Dn.T).max(1)
    for m in pred:
        ok = np.isfinite(pred[m]).all(1)
        r = np.full(n, np.nan)
        r[ok] = corr_rows(pred[m][ok], D[ok])
        df[f"r_{m}"] = r
        df[f"nn_{m}"] = nn[m]
        df[f"norm_{m}"] = np.where(ok, np.linalg.norm(np.nan_to_num(pred[m] - mu_tr), axis=1), np.nan)
    return df


def priors(df, P):
    """测量前先验。剂量 / 跨细胞系先验来自同一化合物组（B / T 按化合物划分，因此不跨组泄漏）；注释先验只用训练池 P。"""
    out = {k: np.full(len(df), np.nan) for k in PRIOR_F + XLINE_F}
    rho, eff = df.rho.to_numpy(), df.log_eff.to_numpy()
    for (p, l), g in df.groupby(["perturbation", "cell_line"]):
        idx = g.index.to_numpy()
        for i in idx:
            o = idx[idx != i]
            out["d_rho"][i], out["d_eff"][i] = rho[o].mean(), eff[o].mean()
    for (p, dz), g in df.groupby(["perturbation", "dose"]):
        idx = g.index.to_numpy()
        for i in idx:
            o = idx[idx != i]
            if len(o):
                out["x_rho"][i], out["x_rho_min"][i], out["x_eff"][i] = rho[o].mean(), rho[o].min(), eff[o].mean()
    Pd = df.iloc[P]
    tab = Pd.groupby(["target", "cell_line", "dose"]).agg(r=("rho", "mean"), e=("log_eff", "mean"))
    tab2 = Pd.groupby(["path2", "cell_line", "dose"]).agg(r=("rho", "mean"), e=("log_eff", "mean"))
    inP = np.zeros(len(df), bool)
    inP[P] = True
    for i in range(len(df)):
        for t, col in ((tab, "target"), (tab2, "path2")):
            k = (df[col].iat[i], df.cell_line.iat[i], df.dose.iat[i])
            if k in t.index:
                same = Pd[(Pd[col] == k[0]) & (Pd.cell_line == k[1]) & (Pd.dose == k[2]) & (Pd.perturbation != df.perturbation.iat[i])]
                if len(same):
                    out["t_rho"][i], out["t_eff"][i] = same.rho.mean(), same.log_eff.mean()
                    break
    return out


def run_fold(rng, df, f):
    P = np.where((df.fold != f) & df.e.notna())[0]
    drugs = rng.permutation(df.perturbation[(df.fold == f) & df.e.notna()].unique())
    half = set(drugs[: len(drugs) // 2])
    te = np.where((df.fold == f) & df.e.notna())[0]
    B = te[df.perturbation.iloc[te].isin(half).to_numpy()]
    T = te[~df.perturbation.iloc[te].isin(half).to_numpy()]
    others = np.r_[B, T]
    F = {c: df[c].to_numpy(dtype=float) for c in ["e", "rho", *DESIGN_F, *MODEL_F]}
    F.update(priors(df, P))
    X = lambda cols: np.column_stack([F[c] for c in cols])  # noqa: E731
    # P 内交叉拟合按化合物分组（剂量 / 跨细胞系先验来自同一化合物），否则 P 上的拟合值过于乐观
    cf = lambda Xm, y: c3.crossfit_on_P(Xm, y, P, others, groups=df.perturbation.to_numpy())  # noqa: E731
    F["rho_t_prior"] = cf(X([*DESIGN_F, *PRIOR_F]), F["rho"])
    F["rho_t_xline"] = cf(X([*DESIGN_F, *PRIOR_F, *XLINE_F]), F["rho"])
    e = F["e"]
    ups, sc = {"SCP": np.full(len(T), c3.scp_q(e[B]))}, {}
    for k, cols in {"NCP-model": MODEL_F, "NCP-design": [*MODEL_F, *DESIGN_F],
                    "NCP-prior": ["rho_t_prior", *MODEL_F, *DESIGN_F, *PRIOR_F],
                    "NCP-xline": ["rho_t_xline", *MODEL_F, *DESIGN_F, *PRIOR_F, *XLINE_F]}.items():
        s = np.exp(cf(X(cols), np.log(e + 1e-6)))
        sc[k] = s
        ups[k] = s[T] * c3.scp_q(e[B] / s[B])
    ups["Rob2-xline"] = sc["NCP-xline"][T] * c3.robust_q(e[B] / sc["NCP-xline"][B], 2)
    s = sc["NCP-model"]
    edges = np.quantile(F["rho"][P], [1 / 3, 2 / 3])
    bB, bT = np.digitize(F["rho"][B], edges), np.digitize(F["rho"][T], edges)
    qm = {b: c3.scp_q((e[B] / s[B])[bB == b]) for b in range(3)}
    ups["Oracle-Mond"] = s[T] * np.array([qm[b] for b in bT])
    rb = np.digitize(F["rho"][T], np.quantile(df.rho[df.e.notna()], [1 / 3, 2 / 3]))
    res = {}
    for k, u in ups.items():
        cov = e[T] <= u
        res[k] = dict(n_cov=cov.sum(), n=len(cov), cov_t0=cov[rb == 0].mean() if (rb == 0).any() else np.nan,
                      n_t0=(rb == 0).sum(), width=np.median(u), info=np.mean(u < 0.8), augrc=p3.augrc(-u, e[T]))
    r = 1 - e
    thr = float(np.median(r[P]))
    good = r[T] > thr
    for name, cols in {"model": MODEL_F, "xline": ["rho_t_xline", *MODEL_F, *DESIGN_F, *PRIOR_F, *XLINE_F]}.items():
        mu = cf(X(cols), r)
        sel = cs.bh(cs.conformal_p(mu[B], r[B] <= thr, mu[T]), cs.Q)
        res[f"sel-{name}"] = dict(fdp=(~good[sel]).mean() if sel.any() else 0.0, power=(sel & good).sum() / max(good.sum(), 1),
                                  n_sel=sel.sum())
    res["_r_prior"] = np.corrcoef(F["rho_t_prior"][T], F["rho"][T])[0, 1]
    res["_r_xline"] = np.corrcoef(F["rho_t_xline"][T], F["rho"][T])[0, 1]
    return res


def main(model="xline", reps=20):
    df, D = observe()
    df = fit_models(df, D)
    df.to_csv(RES / "per_condition.csv", index=False)
    lines = [f"sci-Plex3（24 h）：{len(df)} 个条件（细胞系 × 化合物 × 剂量，两个重复孔）；"
             f"ρ̂_rep 中位 {df.rho.median():.3f}（随机对半 ρ̂_half {df.rho_half.median():.3f}）"]
    lines.append(f"{'模型':<8}{'n':>6}{'r 中位':>8}{'ρs(r, ρ̂_rep)':>14}{'ρs(r, ρ̂_half)':>15}{'ρs(r, log 效应)':>16}")
    for m in ("mean", "target", "xline"):
        s = df[df[f"r_{m}"].notna()]
        lines.append(f"{m:<8}{len(s):>6}{s[f'r_{m}'].median():>8.3f}{spearmanr(s[f'r_{m}'], s.rho)[0]:>14.2f}"
                     f"{spearmanr(s[f'r_{m}'], s.rho_half)[0]:>15.2f}{spearmanr(s[f'r_{m}'], s.log_eff)[0]:>16.2f}")
    df["e"] = 1 - df[f"r_{model}"]
    for k in MODEL_F:
        df[k] = df[f"{k}_{model}"]
    rng = np.random.default_rng(SEED)
    res = [run_fold(rng, df, f) for f in range(K) for _ in range(reps)]
    lines.append(f"\nC3（模型 {model}；每折测试化合物对半分 B / T，每折 {reps} 次；α = {c3.ALPHA}）：r(ρ̃, ρ̂) 剂量 + 注释 "
                 f"{np.nanmedian([x['_r_prior'] for x in res]):.2f}，+ 跨细胞系 {np.nanmedian([x['_r_xline'] for x in res]):.2f}")
    lines.append(f"{'方法':<14}{'合并覆盖':>9}{'低ρ̂档':>8}{'上界中位':>9}{'有信息':>8}{'AUGRC':>8}")
    for k in ["SCP", "NCP-model", "NCP-design", "NCP-prior", "NCP-xline", "Rob2-xline", "Oracle-Mond"]:
        v = {m: np.array([x[k][m] for x in res], float) for m in res[0][k]}
        low = np.nansum(v["cov_t0"] * v["n_t0"]) / v["n_t0"].sum()
        lines.append(f"{k:<14}{v['n_cov'].sum() / v['n'].sum():>9.3f}{low:>8.3f}{np.median(v['width']):>9.3f}"
                     f"{v['info'].mean():>8.2f}{v['augrc'].mean():>8.3f}")
    lines.append(f"\n保形选择（好预测 r > 训练池中位，FDR ≤ {cs.Q}）")
    for k in ["sel-model", "sel-xline"]:
        v = {m: np.array([x[k][m] for x in res], float) for m in res[0][k]}
        lines.append(f"{k[4:]:<10} 平均 FDP {v['fdp'].mean():.3f}  功效 {v['power'].mean():.3f}  选中 {v['n_sel'].mean():.1f}")
    txt = "\n".join(lines)
    print(txt)
    (RES / f"c23_{model}.txt").write_text(txt + "\n")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "xline", int(sys.argv[2]) if len(sys.argv) > 2 else 20)
