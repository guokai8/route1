"""
sciplex3_c1.py —— sci-Plex3 的随机对半信度检查与重复孔参考。

sci-Plex 中每个培养孔（细胞系 × 化合物 × 剂量 × 重复）用核哈希标记；obs 中的 well 是 sci-RNA-seq 的 RT 孔（技术批次），
不是培养孔。因此培养孔 = (cell_line, perturbation, dose, replicate)，每个条件两个重复孔（rep1 / rep2）。
响应：R = 孔均值 − 同细胞系 vehicle（dose 0）均值；随机半 h 来自 sciplex3_agg.py。
检查
  1. 伪扰动：vehicle 细胞的不重叠子集（大小按药物孔细胞数抽取，真值信度 0）。对照 = 另一个重复的 vehicle（留一重复）
     或同一重复中不在子集里的 vehicle 细胞（同孔对照）
  2. 重复孔：rep1 与 rep2 全孔响应的相关（不共享孔的信度参考）vs 两个孔各自的随机对半信度（Spearman–Brown）
输出：results/sciplex3/c1.txt、c1_pseudo.csv、units.csv（每个培养孔：细胞系、化合物、剂量、重复、细胞数、对半信度）
运行：.venv/bin/python -I -B code/analysis/sciplex3_c1.py
"""
import pathlib
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from tahoe_c1 import rowcorr, sb  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[2]
AGG = ROOT / "data" / "sciplex3" / "sciplex3_agg.npz"
OUT = ROOT / "results" / "sciplex3"
SEED, MIN_CELLS = 20261202, 10


def load():
    """按培养孔 × 半合并（跨 RT 孔求和），返回组表、两半均值、vehicle 逐细胞矩阵。"""
    z = np.load(AGG)
    d = pd.DataFrame({k: z[k] for k in ["cell_line", "perturbation", "dose", "replicate", "h"]})
    S, N = z["S"].astype(np.float64), z["N"]
    key = pd.MultiIndex.from_frame(d)
    codes, uniq = pd.factorize(key)
    Sg = np.zeros((len(uniq), S.shape[1]))
    np.add.at(Sg, codes, S)
    Ng = np.bincount(codes, weights=N, minlength=len(uniq))
    g = pd.DataFrame(list(uniq), columns=d.columns)
    g["N"] = Ng.astype(int)
    vc = dict(X=z["Xc"].astype(np.float64), line=z["ctrl_cell_line"], rep=z["ctrl_replicate"], h=z["ctrl_h"])
    return g, Sg, vc, z["genes"]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    g, Sg, vc, genes = load()
    g["row"] = np.arange(len(g))
    w = g.pivot_table(index=["cell_line", "perturbation", "dose", "replicate"], columns="h", values="row", aggfunc="first").dropna().astype(int)
    n = g.N.to_numpy()
    U = w.reset_index()
    U["n_cells"] = n[U[0]] + n[U[1]]
    U = U[np.minimum(n[U[0]], n[U[1]]) >= MIN_CELLS].reset_index(drop=True)
    M0, M1 = Sg[U[0]] / n[U[0], None], Sg[U[1]] / n[U[1], None]
    # vehicle 均值（同细胞系，两重复合并，按半）
    X, vl, vr, vh = vc["X"], vc["line"], vc["rep"], vc["h"]
    veh = {(l, b): X[(vl == l) & (vh == b)].mean(0) for l in np.unique(vl) for b in (0, 1)}
    R0 = M0 - np.stack([veh[(l, 0)] for l in U.cell_line])
    R1 = M1 - np.stack([veh[(l, 1)] for l in U.cell_line])
    drug = (U.dose > 0).to_numpy()
    U["rho"] = sb(rowcorr(R0, R1))
    U.loc[~drug, "rho"] = np.nan

    lines = [f"sci-Plex3（24 h）：培养孔 {drug.sum()} 个（细胞系 × 化合物 × 剂量 × 重复），细胞中位 {U.n_cells[drug].median():.0f}；"
             f"vehicle 细胞 {len(X)}"]
    # 1. 伪扰动
    rng = np.random.default_rng(SEED)
    sizes = U.n_cells[drug].to_numpy()
    rows = []
    for l in np.unique(vl):
        for r in np.unique(vr):
            cells = rng.permutation(np.where((vl == l) & (vr == r))[0])
            other = np.where((vl == l) & (vr != r))[0]
            o = [X[other[vh[other] == b]].mean(0) for b in (0, 1)]
            pos = 0
            while True:
                m = int(rng.choice(sizes))
                if pos + m > len(cells):
                    break
                sub, pos = cells[pos:pos + m], pos + m
                rest = np.setdiff1d(np.where((vl == l) & (vr == r))[0], sub)
                hs = [X[sub[vh[sub] == b]].mean(0) for b in (0, 1)]
                ws = [X[rest[vh[rest] == b]].mean(0) for b in (0, 1)]
                rows.append(dict(cell_line=l, replicate=r, n_cells=m,
                                 rho_other_rep=float(sb(rowcorr((hs[0] - o[0])[None], (hs[1] - o[1])[None]))[0]),
                                 rho_same_rep=float(sb(rowcorr((hs[0] - ws[0])[None], (hs[1] - ws[1])[None]))[0])))
    P = pd.DataFrame(rows)
    P.to_csv(OUT / "c1_pseudo.csv", index=False)
    lines.append(f"\n1. 伪扰动（vehicle 子集，n = {len(P)}，细胞中位 {P.n_cells.median():.0f}）")
    for col, lab in [("rho_other_rep", "对照 = 另一重复"), ("rho_same_rep", "对照 = 同重复其余细胞")]:
        x = P[col]
        lines.append(f"   {lab:<16} RH-SB 中位 {x.median():.3f}，≥ 0.5 {np.mean(x >= 0.5):.1%}，剂量 ρs {x.corr(P.n_cells, method='spearman'):+.2f}")
    # 2. 重复孔
    D = U[drug]
    R = (R0 + R1) / 2
    pairs = []
    for (l, p, dz), gg in D.groupby(["cell_line", "perturbation", "dose"]):
        if len(gg) != 2:
            continue
        i, j = gg.index
        pairs.append(dict(cell_line=l, perturbation=p, dose=dz, rep=float(rowcorr(R[[i]], R[[j]])[0]),
                          rho_half=(U.rho[i] + U.rho[j]) / 2, n_cells=(U.n_cells[i] + U.n_cells[j]) / 2))
    Q = pd.DataFrame(pairs)
    Q.to_csv(OUT / "c1_replicates.csv", index=False)
    lines.append(f"\n2. 重复孔（{len(Q)} 个条件）：随机对半 ρ̂ 中位 {Q.rho_half.median():.3f} | 两孔相关中位 {Q.rep.median():.3f} | "
                 f"对半 > 两孔 {np.mean(Q.rho_half > Q.rep):.0%} | Spearman(对半, 两孔) {Q.rho_half.corr(Q.rep, method='spearman'):.2f}")
    for l, gg in Q.groupby("cell_line"):
        lines.append(f"   {l:<6} n = {len(gg):>4}：对半 {gg.rho_half.median():.3f}，两孔 {gg.rep.median():.3f}")
    U.drop(columns=[0, 1]).to_csv(OUT / "units.csv", index=False)
    np.savez_compressed(OUT / "responses.npz", R=R.astype(np.float32), R0=R0.astype(np.float32), R1=R1.astype(np.float32),
                        genes=genes)
    txt = "\n".join(lines)
    print(txt)
    (OUT / "c1.txt").write_text(txt + "\n")


if __name__ == "__main__":
    main()
