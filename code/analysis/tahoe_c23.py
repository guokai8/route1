"""
tahoe_c23.py —— Tahoe-100M 上的 C2 / C3：只用有重复孔的药物剂量条件（不共享孔的信度参考）。

背景（tahoe_c1.py；Huang arXiv:2611.01604）：同一孔内约 47 个细胞系共享孔成分。随机对半信度被抬高
（DMSO 伪扰动中位 0.74），同孔其他细胞系作为输入的预测也被抬高。因此这里：
  单位      （条件 c, 细胞系 l），条件 = 药物 × 剂量，取 c 的两个孔 a、b（优先不同板）
  观测      R_a(l)：孔 a 中细胞系 l 的响应（相对同板 DMSO）
  信度      ρ̂_rep = corr(R_a(l), R_b(l))——单孔测量的信度，两孔不共享孔成分
  模型      mean       细胞系 l 在训练药物上的平均响应（训练 = 不含测试药物任何剂量的全部药物孔）
            xline_rep  孔 b 中其他细胞系对 c 的平均响应（不共享孔，无泄漏）
            xline_same 孔 a 中其他细胞系对 c 的平均响应（与观测共享孔，有泄漏；仅作对照）
  折        按药物 5 折；C3 折内按条件对半分 B / T（同一条件的全部细胞系在同一侧）
  先验      跨细胞系：同条件其他细胞系的 ρ̂_rep（均值、最小）与 log 效应（同一条件组内）
            细胞系：细胞系 l 在训练池中的中位 log 效应与中位随机对半信度（投影后）
            设计：log 细胞数、log 剂量
方法 / 选择同 sciplex3_c23.py；另加跨折合并校准（Pool-：校准集 = 其余各折约 86 个条件）与按条件分组的
  CDF 合并分位数（GPool-，Dunn et al. 2023：同一条件的细胞系共享药物与孔，不能当作独立样本），以及单次子抽样
  （Sub1-：每个校准条件取 1 个单位，有有限样本保证）
运行：.venv/bin/python -I -B code/analysis/tahoe_c23.py [xline_rep|xline_same|mean] [每折重复，默认 20]
输出：results/tahoe/c23_<model>.txt、per_unit.csv
"""
import ast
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
import tahoe_c1 as tc  # noqa: E402

warnings.filterwarnings("ignore")
OUT = tc.OUT
SEED, K = 20261202, 5
MODEL_F = ["nn", "norm"]
DESIGN_F = ["log_cells", "log_dose"]
PRIOR_F = ["l_eff", "l_rho"]
XLINE_F = ["x_rho", "x_rho_min", "x_eff"]


def dose_of(s: str) -> float:
    try:
        return float(ast.literal_eval(s)[0][1])
    except (ValueError, SyntaxError, IndexError):
        return np.nan


def build():
    W, R0, R1, U, d = tc.compute()
    R = (R0 + R1) / 2
    W = W[W.ok & ~W.is_dmso].copy()
    W["cond"] = W.drugconc.str.replace(" ", "")
    W["drug_n"] = W.drug.str.strip()
    W["dose"] = W.drugconc.map(dose_of)
    wells = W.drop_duplicates("sample").groupby("cond")[["sample", "plate"]].apply(lambda g: list(zip(g["sample"], g.plate)))
    pick = {}
    for c, ws in wells.items():
        if len(ws) < 2:
            continue
        ws = sorted(ws)
        a = ws[0]
        b = next((w for w in ws[1:] if w[1] != a[1]), ws[1])
        pick[c] = (a[0], b[0])
    idx = {(s, l): i for i, s, l in zip(W.index, W["sample"], W.cell_line)}
    rows, Ra, Rb, Pr, Ps = [], [], [], [], []
    for c, (a, b) in pick.items():
        la = W[W["sample"] == a]
        lb = W[W["sample"] == b]
        common = sorted(set(la.cell_line) & set(lb.cell_line))
        for l in common:
            ia, ib = idx[(a, l)], idx[(b, l)]
            oa = [idx[(a, m)] for m in common if m != l]
            ob = [idx[(b, m)] for m in common if m != l]
            rows.append(dict(cond=c, drug=W.drug_n[ia], dose=W.dose[ia], cell_line=l, well_a=a, well_b=b,
                             cross_plate=bool(W.plate[ia] != W.plate[ib]),
                             n_cells=W.n_cells[ia], rho_half=W.rho[ia], rho_proj=W.rho_proj[ia]))
            Ra.append(R[ia])
            Rb.append(R[ib])
            Pr.append(R[ob].mean(0))
            Ps.append(R[oa].mean(0))
    df = pd.DataFrame(rows)
    Ra, Rb = np.array(Ra), np.array(Rb)
    df["rho"] = tc.rowcorr(Ra, Rb)
    df["log_eff"] = np.log(np.linalg.norm(Ra, axis=1))
    df["log_cells"] = np.log(df.n_cells)
    df["log_dose"] = np.log10(df.dose)
    # 训练池（mean 模型与细胞系先验）：全部药物孔
    pool = W[["drug_n", "cell_line", "rho_proj", "cond", "rho", "n_cells"]].copy()
    pool["log_eff"] = np.log(np.linalg.norm(R[W.index], axis=1))
    return df, Ra, np.array(Pr), np.array(Ps), pool, R[W.index]


def fit(df, Ra, Pr, Ps, pool, Rpool):
    drugs = np.array(sorted(df.drug.unique()))
    f_of = dict(zip(np.random.default_rng(SEED).permutation(drugs), np.arange(len(drugs)) % K))
    df["fold"] = df.drug.map(f_of)
    n, G = Ra.shape
    pred = {"mean": np.zeros((n, G)), "xline_rep": Pr, "xline_same": Ps}
    df["l_eff"], df["l_rho"] = np.nan, np.nan
    for f in range(K):
        te = np.where(df.fold == f)[0]
        trm = ~pool.drug_n.isin(df.drug[te].unique()).to_numpy()
        tp = pool[trm]
        mu = {l: Rpool[trm][(tp.cell_line == l).to_numpy()].mean(0) for l in df.cell_line.iloc[te].unique()}
        le = tp.groupby("cell_line").log_eff.median()
        lr = tp.groupby("cell_line").rho_proj.median()
        for i in te:
            l = df.cell_line.iat[i]
            pred["mean"][i] = mu[l]
            df.loc[i, "l_eff"], df.loc[i, "l_rho"] = le.get(l, np.nan), lr.get(l, np.nan)
    for m, P in pred.items():
        df[f"r_{m}"] = tc.rowcorr(P, Ra)
        df[f"norm_{m}"] = np.linalg.norm(P, axis=1)
        nn = np.full(n, np.nan)
        for f in range(K):
            te, tr = np.where(df.fold == f)[0], np.where(df.fold != f)[0]
            Dn = Ra[tr] / np.linalg.norm(Ra[tr], axis=1, keepdims=True)
            Pn = P[te] / np.linalg.norm(P[te], axis=1, keepdims=True)
            nn[te] = (Pn @ Dn.T).max(1)
        df[f"nn_{m}"] = nn
    return df


def xline_priors(df):
    out = {k: np.full(len(df), np.nan) for k in XLINE_F}
    rho, eff = df.rho.to_numpy(), df.log_eff.to_numpy()
    for c, g in df.groupby("cond"):
        idx = g.index.to_numpy()
        tot_r, tot_e = rho[idx].sum(), eff[idx].sum()
        for i in idx:
            o = idx[idx != i]
            out["x_rho"][i] = (tot_r - rho[i]) / len(o)
            out["x_rho_min"][i] = rho[o].min()
            out["x_eff"][i] = (tot_e - eff[i]) / len(o)
    return out


def group_q(s, groups, alpha=c3.ALPHA):
    """按条件分组的保形分位数（Dunn et al. 2022 的 CDF 合并）：每组总权重 1，水平 (1 − α)(1 + 1/G)。"""
    g, inv, cnt = np.unique(groups, return_inverse=True, return_counts=True)
    w = 1.0 / cnt[inv]
    lev = (1 - alpha) * (1 + 1 / len(g))
    if lev >= 1:
        return np.inf
    o = np.argsort(s)
    cw = np.cumsum(w[o]) / len(g)
    return float(s[o][np.searchsorted(cw, lev)])


def run_fold(rng, df, XP, f):
    P = np.where(df.fold != f)[0]
    conds = rng.permutation(df.cond[df.fold == f].unique())
    half = set(conds[: len(conds) // 2])
    te = np.where(df.fold == f)[0]
    inB = df.cond.iloc[te].isin(half).to_numpy()
    B, T = te[inB], te[~inB]
    others = np.r_[B, T]
    F = {c: df[c].to_numpy(dtype=float) for c in ["e", "rho", *DESIGN_F, *PRIOR_F, *MODEL_F]}
    F.update(XP)
    X = lambda cols: np.column_stack([F[c] for c in cols])  # noqa: E731
    # P 内交叉拟合按条件分组（同一条件的细胞系共享药物与孔，且跨细胞系先验来自同条件），否则 P 上的拟合值过于乐观
    cf = lambda Xm, y: c3.crossfit_on_P(Xm, y, P, others, groups=df.cond.to_numpy())  # noqa: E731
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
    # 跨折合并校准：校准集 = P（其余各折的条件，约 86 个；尺度为 P 内交叉拟合值）
    grp = df.cond.to_numpy()
    sx = sc["NCP-xline"]
    ups["Pool-SCP"] = np.full(len(T), c3.scp_q(e[P]))
    ups["Pool-NCP-xline"] = sx[T] * c3.scp_q(e[P] / sx[P])
    ups["GPool-SCP"] = np.full(len(T), group_q(e[P], grp[P]))
    ups["GPool-NCP-xline"] = sx[T] * group_q(e[P] / sx[P], grp[P])
    ups["GPool-Rob2-xline"] = sx[T] * group_q(e[P] / sx[P], grp[P], alpha=c3.ALPHA / 2)
    # 单次子抽样（Dunn et al. 2023）：每个校准条件随机取 1 个单位，再做普通分裂保形——组可交换时有有限样本保证
    one = np.array([rng.choice(np.where(grp[P] == g)[0]) for g in np.unique(grp[P])])
    Ps = P[one]
    ups["Sub1-SCP"] = np.full(len(T), c3.scp_q(e[Ps]))
    ups["Sub1-NCP-xline"] = sx[T] * c3.scp_q(e[Ps] / sx[Ps])
    rb = np.digitize(F["rho"][T], np.quantile(df.rho, [1 / 3, 2 / 3]))
    res = {}
    for k, u in ups.items():
        cov = e[T] <= u
        xp = df.cross_plate.to_numpy()[T]  # 审稿意见 R2-M7：两孔是否在不同板
        res[k] = dict(n_cov=cov.sum(), n=len(cov), cov_t0=cov[rb == 0].mean() if (rb == 0).any() else np.nan,
                      n_t0=(rb == 0).sum(), width=np.median(u), info=np.mean(u < 0.8), augrc=p3.augrc(-u, e[T]),
                      n_cov_x=cov[xp].sum(), n_x=xp.sum(), n_cov_s=cov[~xp].sum(), n_s=(~xp).sum())
    r = 1 - e
    thr = float(np.median(r[P]))
    good = r[T] > thr
    for name, cols in {"model": MODEL_F, "xline": ["rho_t_xline", *MODEL_F, *DESIGN_F, *PRIOR_F, *XLINE_F]}.items():
        mu = cf(X(cols), r)
        sel = cs.bh(cs.conformal_p(mu[B], r[B] <= thr, mu[T]), cs.Q)
        res[f"sel-{name}"] = dict(fdp=(~good[sel]).mean() if sel.any() else 0.0, power=(sel & good).sum() / max(good.sum(), 1),
                                  n_sel=sel.sum())
    # 合并校准的选择：校准 = P（按条件加权，每组总权重 1）
    gsize = pd.Series(grp).map(pd.Series(grp).value_counts()).to_numpy()
    for name, cols in {"model": MODEL_F, "xline": ["rho_t_xline", *MODEL_F, *DESIGN_F, *PRIOR_F, *XLINE_F]}.items():
        mu = cf(X(cols), r)
        pv = cs.conformal_p(mu[P], r[P] <= thr, mu[T], 1.0 / gsize[P], 1.0 / gsize[T])
        sel = cs.bh(pv, cs.Q)
        res[f"sel-{name}-gpool"] = dict(fdp=(~good[sel]).mean() if sel.any() else 0.0,
                                        power=(sel & good).sum() / max(good.sum(), 1), n_sel=sel.sum())
    res["_r_prior"] = np.corrcoef(F["rho_t_prior"][T], F["rho"][T])[0, 1]
    res["_r_xline"] = np.corrcoef(F["rho_t_xline"][T], F["rho"][T])[0, 1]
    return res


def main(model="xline_rep", reps=20):
    df, Ra, Pr, Ps, pool, Rpool = build()
    df = fit(df, Ra, Pr, Ps, pool, Rpool)
    df.to_csv(OUT / "per_unit.csv", index=False)
    lines = [f"Tahoe-100M 重复孔条件：{df.cond.nunique()} 个药物剂量（{df.drug.nunique()} 个药物）× 细胞系 = {len(df)} 个单位；"
             f"ρ̂_rep（两孔相关）中位 {df.rho.median():.3f}，随机对半 {df.rho_half.median():.3f}，投影后 {df.rho_proj.median():.3f}"]
    lines.append(f"{'模型':<12}{'r 中位':>8}{'ρs(r, ρ̂_rep)':>14}{'ρs(r, ρ̂_half)':>15}{'ρs(r, log 效应)':>16}")
    for m in ("mean", "xline_rep", "xline_same"):
        lines.append(f"{m:<12}{df[f'r_{m}'].median():>8.3f}{spearmanr(df[f'r_{m}'], df.rho)[0]:>14.2f}"
                     f"{spearmanr(df[f'r_{m}'], df.rho_half)[0]:>15.2f}{spearmanr(df[f'r_{m}'], df.log_eff)[0]:>16.2f}")
    rep = pool.cond.isin(set(df.cond))
    for flag, g in pool.groupby(rep):  # 审稿意见 R2-M7：有重复孔的条件是否有代表性
        lines.append(f"{'有重复孔' if flag else '无重复孔'}的条件：{g.cond.nunique()} 个（{g.drug_n.nunique()} 个药物），孔 × 细胞系 {len(g)}；"
                     f"log 效应中位 {g.log_eff.median():.2f}，随机对半信度中位 {g.rho.median():.3f}，投影后 {g.rho_proj.median():.3f}，细胞中位 {g.n_cells.median():.0f}")
    for xp, g in df.groupby("cross_plate"):  # 审稿意见 R2-M7：同板 / 跨板两孔分层
        lines.append(f"{'跨板' if xp else '同板'}：{g.cond.nunique()} 个条件、{len(g)} 个单位；ρ̂_rep 中位 {g.rho.median():.3f}；"
                     f"ρs(r_xline_rep, ρ̂_rep) {spearmanr(g.r_xline_rep, g.rho)[0]:.2f}，ρs(r_xline_rep, 随机对半) {spearmanr(g.r_xline_rep, g.rho_half)[0]:.2f}")
    df["e"] = 1 - df[f"r_{model}"]
    for k in MODEL_F:
        df[k] = df[f"{k}_{model}"]
    XP = xline_priors(df)
    rng = np.random.default_rng(SEED)
    res = [run_fold(rng, df, XP, f) for f in range(K) for _ in range(reps)]
    lines.append(f"\nC3（模型 {model}；每折条件对半分 B / T，每折 {reps} 次；α = {c3.ALPHA}）：r(ρ̃, ρ̂) 设计 + 细胞系 "
                 f"{np.nanmedian([x['_r_prior'] for x in res]):.2f}，+ 跨细胞系 {np.nanmedian([x['_r_xline'] for x in res]):.2f}")
    lines.append(f"{'方法':<14}{'合并覆盖':>9}{'低ρ̂档':>8}{'上界中位':>9}{'有信息':>8}{'AUGRC':>8}{'跨板':>8}{'同板':>8}")
    for k in ["SCP", "NCP-model", "NCP-design", "NCP-prior", "NCP-xline", "Rob2-xline", "Oracle-Mond",
              "Pool-SCP", "Pool-NCP-xline", "GPool-SCP", "GPool-NCP-xline", "GPool-Rob2-xline", "Sub1-SCP", "Sub1-NCP-xline"]:
        v = {m: np.array([x[k][m] for x in res], float) for m in res[0][k]}
        low = np.nansum(v["cov_t0"] * v["n_t0"]) / v["n_t0"].sum()
        lines.append(f"{k:<14}{v['n_cov'].sum() / v['n'].sum():>9.3f}{low:>8.3f}{np.median(v['width']):>9.3f}"
                     f"{v['info'].mean():>8.2f}{v['augrc'].mean():>8.3f}"
                     f"{v['n_cov_x'].sum() / max(v['n_x'].sum(), 1):>8.3f}{v['n_cov_s'].sum() / max(v['n_s'].sum(), 1):>8.3f}")
    lines.append(f"\n保形选择（好预测 r > 训练池中位，FDR ≤ {cs.Q}）")
    for k in ["sel-model", "sel-xline", "sel-model-gpool", "sel-xline-gpool"]:
        v = {m: np.array([x[k][m] for x in res], float) for m in res[0][k]}
        lines.append(f"{k[4:]:<14} 平均 FDP {v['fdp'].mean():.3f}  功效 {v['power'].mean():.3f}  选中 {v['n_sel'].mean():.1f}")
    txt = "\n".join(lines)
    print(txt)
    (OUT / f"c23_{model}.txt").write_text(txt + "\n")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "xline_rep", int(sys.argv[2]) if len(sys.argv) > 2 else 20)
