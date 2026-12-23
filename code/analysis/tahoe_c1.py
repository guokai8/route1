"""
tahoe_c1.py —— Tahoe-100M（47–50 个细胞系混养于同一孔）的随机对半信度检查：同孔效应。

数据：data/tahoe/tahoe_agg.npz（tahoe_agg_colab.py 在 Colab 上生成；每组 = 孔 × 细胞系 × 随机半 h 的 log1p(CP10K) 均值）
响应：R(w, l) = M(w, l) − 对照(l, 板)；对照 = 同板 DMSO 孔（板 13 标签不可靠，按 Huang arXiv:2611.01604 排除）
三项检查
  1. 伪扰动：DMSO 孔 × 细胞系（真值信度 0）。对照 = 同板另一个 DMSO 孔（留一孔），两半分别对两半；Spearman–Brown 校正
  2. 同孔成分投影：u(w, l) = 同孔其他细胞系响应的平均（两半合并）；把 u 的方向从两半响应中投影掉再算信度
     （DMSO 孔里 u 只含孔内的公共干扰；药物孔里 u 还含药物在各细胞系间共有的真实效应——见第 3 项）
  3. 重复孔：同一药物剂量在 ≥ 2 个孔（不同孔位 / 板）中出现时，两孔的全孔响应相关 = 不共享孔的信度参考；
     与同一（条件、细胞系）的随机对半信度、投影后信度比较
输出：results/tahoe/c1.txt、c1_pseudo.csv、c1_replicates.csv
运行：.venv/bin/python -I -B code/analysis/tahoe_c1.py
"""
import pathlib

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[2]
AGG = ROOT / "data" / "tahoe" / "tahoe_agg.npz"
OUT = ROOT / "results" / "tahoe"
MIN_CELLS = 50  # 每半最少细胞


def sb(r):
    r = np.asarray(r, float)
    return 2 * r / (1 + r)


def rowcorr(A, B):
    A = A - A.mean(1, keepdims=True)
    B = B - B.mean(1, keepdims=True)
    return (A * B).sum(1) / np.sqrt((A * A).sum(1) * (B * B).sum(1))


def proj_out(X, U):
    """逐行把 U 的方向从 X 中去掉。"""
    Un = U / np.linalg.norm(U, axis=1, keepdims=True)
    return X - (X * Un).sum(1, keepdims=True) * Un


def load():
    z = np.load(AGG)
    d = pd.DataFrame({k: z[k] for k in ["sample", "cell_line", "h", "plate", "drug", "drugconc"]})
    d["N"] = z["N"]
    keep = (d.plate != "plate13").to_numpy()
    return d[keep].reset_index(drop=True), z["M"][keep].astype(np.float64)


def compute():
    """每个（孔、细胞系）的两半响应 R0 / R1、同孔成分 U、单位表 W（含随机对半信度与投影后信度）。"""
    d, M = load()
    d["row"] = np.arange(len(d))
    # 每个（孔、细胞系）两半的行号
    wide = d.pivot_table(index=["sample", "cell_line"], columns="h", values="row", aggfunc="first").dropna().astype(int)
    nn = d.pivot_table(index=["sample", "cell_line"], columns="h", values="N", aggfunc="first").loc[wide.index]
    meta = d.drop_duplicates("sample").set_index("sample")[["plate", "drug", "drugconc"]]
    wide = wide[(nn.min(1) >= MIN_CELLS).to_numpy()]
    nn = nn.loc[wide.index]
    W = wide.reset_index()
    W = W.join(meta, on="sample")
    W["n_cells"] = nn.sum(1).to_numpy()
    H0, H1 = M[W[0].to_numpy()], M[W[1].to_numpy()]
    is_dmso = (W.drug == "DMSO_TF").to_numpy()
    print(f"（孔 × 细胞系）{len(W)} 个，DMSO {is_dmso.sum()} 个；板 {W.plate.nunique()} 块（不含板 13）")

    # 对照：每（板、细胞系、半）的 DMSO 孔均值；伪扰动用留一孔对照
    D = W[is_dmso]
    ctrl = {}
    for (p, l), g in D.groupby(["plate", "cell_line"]):
        ctrl[(p, l)] = g.index.to_numpy()
    def control(i, half, leave=None):
        ids = [j for j in ctrl.get((W.plate[i], W.cell_line[i]), []) if j != leave]
        if not ids:
            return None
        return (H0 if half == 0 else H1)[ids].mean(0)

    R0, R1, ok = np.zeros_like(H0), np.zeros_like(H1), np.zeros(len(W), bool)
    for i in range(len(W)):
        lv = i if is_dmso[i] else None
        c0, c1 = control(i, 0, lv), control(i, 1, lv)
        if c0 is None:
            continue
        R0[i], R1[i], ok[i] = H0[i] - c0, H1[i] - c1, True
    W["rho"] = np.where(ok, sb(rowcorr(R0, R1)), np.nan)
    # 同孔成分：同孔其他细胞系（两半合并）的平均响应
    R = (R0 + R1) / 2
    U = np.zeros_like(R)
    for s, g in W[ok].groupby("sample"):
        idx = g.index.to_numpy()
        tot = R[idx].sum(0)
        U[idx] = (tot[None, :] - R[idx]) / max(len(idx) - 1, 1)
    W["rho_proj"] = np.where(ok, sb(rowcorr(proj_out(R0, U), proj_out(R1, U))), np.nan)
    W["ok"], W["is_dmso"] = ok, is_dmso
    return W, R0, R1, U, d


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    W, R0, R1, U, d = compute()
    ok, is_dmso = W.ok.to_numpy(), W.is_dmso.to_numpy()
    R = (R0 + R1) / 2

    lines = []
    P = W[is_dmso & ok]
    lines.append(f"1–2. 伪扰动（DMSO 孔 × 细胞系，留一孔对照，n = {len(P)}，细胞中位 {P.n_cells.median():.0f}）")
    for col, lab in [("rho", "随机对半"), ("rho_proj", "投影掉同孔成分后")]:
        x = P[col]
        lines.append(f"   {lab:<14} RH-SB 中位 {x.median():.3f}，≥ 0.5 {np.mean(x >= 0.5):.1%}，"
                     f"剂量 ρs {pd.Series(x).corr(P.n_cells, method='spearman'):+.2f}")
    P[["sample", "plate", "cell_line", "n_cells", "rho", "rho_proj"]].to_csv(OUT / "c1_pseudo.csv", index=False)

    # 3. 重复孔
    T = W[~is_dmso & ok].copy()
    T["cond"] = T.drugconc.str.replace(" ", "")
    rows = []
    for (cond, l), g in T.groupby(["cond", "cell_line"]):
        if g["sample"].nunique() < 2:
            continue
        idx = g.index.to_numpy()
        for a in range(len(idx)):
            for b in range(a + 1, len(idx)):
                i, j = idx[a], idx[b]
                rows.append(dict(cond=cond, cell_line=l, plate_a=W.plate[i], plate_b=W.plate[j],
                                 same_plate=W.plate[i] == W.plate[j],
                                 rep=float(rowcorr(R[[i]], R[[j]])[0]),
                                 rep_proj=float(rowcorr(proj_out(R[[i]], U[[i]]), proj_out(R[[j]], U[[j]]))[0]),
                                 rho_a=W.rho[i], rho_b=W.rho[j], rho_proj_a=W.rho_proj[i], rho_proj_b=W.rho_proj[j],
                                 n_a=W.n_cells[i], n_b=W.n_cells[j]))
    rp = pd.DataFrame(rows)
    rp.to_csv(OUT / "c1_replicates.csv", index=False)
    rp["rho_half"] = (rp.rho_a + rp.rho_b) / 2
    rp["rho_half_proj"] = (rp.rho_proj_a + rp.rho_proj_b) / 2
    lines.append(f"\n3. 重复孔（{rp.cond.nunique()} 个药物剂量 × 细胞系 = {len(rp)} 对；其中同板 {rp.same_plate.sum()} 对）")
    for lab, s in [("全部", rp), ("不同板", rp[~rp.same_plate])]:
        if not len(s):
            continue
        lines.append(f"   {lab:<6} 随机对半 ρ̂ 中位 {s.rho_half.median():.3f} | 两孔相关中位 {s.rep.median():.3f} | "
                     f"投影后：对半 {s.rho_half_proj.median():.3f}，两孔 {s.rep_proj.median():.3f} | "
                     f"对半 > 两孔的比例 {np.mean(s.rho_half > s.rep):.0%}")
        lines.append(f"          Spearman(对半 ρ̂, 两孔相关) {s.rho_half.corr(s.rep, method='spearman'):.2f}，"
                     f"投影后 {s.rho_half_proj.corr(s.rep, method='spearman'):.2f}")
    # 药物孔的信度分布
    lines.append(f"\n药物孔（孔 × 细胞系，n = {len(T)}）：随机对半 ρ̂ 中位 {T.rho.median():.3f}，投影后 {T.rho_proj.median():.3f}")
    W.drop(columns=[0, 1]).to_csv(OUT / "c1_units.csv", index=False)
    txt = "\n".join(lines)
    print(txt)
    (OUT / "c1.txt").write_text(txt + "\n")


if __name__ == "__main__":
    main()
