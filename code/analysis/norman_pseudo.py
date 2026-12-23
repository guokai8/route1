"""
norman_pseudo.py —— Norman 2019 的伪扰动检验与靶向扰动的随机对半信度。

Norman 只有 4 个对照构建体（NegCtrl0/1/10/11），不能像其他筛选一样把每条非靶向 guide 当伪扰动。改为：
  伪扰动 = 一个对照构建体内互不重叠的随机细胞子集，大小按靶向扰动的细胞数分布抽取（真值信度 0）
  对照   = 其余 3 个对照构建体的细胞（留一构建体，按随机比特分两半）
  这样构建体特异的响应（类似 HEK293T 的 guide 特异主轴）与两半共享克隆都会表现为信度膨胀。
另做"构建体内对照"：对照 = 同一构建体中不在该子集里的细胞（去掉构建体效应，只剩克隆共享）。
报告：伪扰动 RH-SB 中位、≥ 0.5 比例、剂量 ρs，留一构建体与构建体内两种对照；以及 NTC 回归前后（主轴由对照构建体的
       构建体均值估计）
靶向扰动：随机对半信度（对照 = 全部对照细胞的两半；去掉被扰动基因），写 results/norman/targets.csv
运行：.venv/bin/python -I -B code/analysis/norman_pseudo.py
"""
import pathlib
import sys

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "software" / "relconf" / "src"))
import relconf as rc  # noqa: E402

AGG = ROOT / "data" / "norman2019" / "norman_agg.npz"
OUT = ROOT / "results" / "norman"
SEED = 20261201


def pear(a, b):
    a, b = a - a.mean(), b - b.mean()
    return float(a @ b / np.sqrt((a @ a) * (b @ b)))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    z = np.load(AGG, allow_pickle=False)
    S, N, cons, pert, genes = z["S"].astype(float), z["N"], z["construct"], z["perturbation"], z["genes"]
    Xc, code, r = z["Xc"].astype(float), z["ctrl_code"], z["ctrl_r"]
    is_ctrl = pert == "control"
    ctrl_ids = np.where(is_ctrl)[0]
    rng = np.random.default_rng(SEED)
    # 靶向扰动（按扰动名合并构建体）的细胞数分布
    tgt = pd.Series(N[~is_ctrl].sum(1), index=pert[~is_ctrl]).groupby(level=0).sum()
    sizes = tgt.to_numpy()
    print(f"Norman 2019：{len(tgt)} 个靶向扰动（单基因 {sum('_' not in p for p in tgt.index)}，组合 {sum('_' in p for p in tgt.index)}），"
          f"细胞中位 {np.median(sizes):.0f}；对照构建体 {[str(cons[i]) for i in ctrl_ids]}，细胞 {N[ctrl_ids].sum(1).tolist()}")

    # 伪扰动：每个对照构建体内不重叠的子集
    rows = []
    H_lco, H_win = [], []
    for k in ctrl_ids:
        cells = rng.permutation(np.where(code == k)[0])
        other = np.where(code != k)[0]
        o0, o1 = Xc[other[r[other] == 0]].mean(0), Xc[other[r[other] == 1]].mean(0)
        pos = 0
        while True:
            m = int(rng.choice(sizes))
            if pos + m > len(cells):
                break
            sub, pos = cells[pos:pos + m], pos + m
            rest = np.setdiff1d(np.where(code == k)[0], sub)
            h = [Xc[sub[r[sub] == b]].mean(0) for b in (0, 1)]
            w = [Xc[rest[r[rest] == b]].mean(0) for b in (0, 1)]
            H_lco.append((h[0] - o0, h[1] - o1))
            H_win.append((h[0] - w[0], h[1] - w[1]))
            rows.append(dict(construct=str(cons[k]), n_cells=m))
    H_lco, H_win = np.array(H_lco), np.array(H_win)
    df = pd.DataFrame(rows)
    df["rh_lco"] = [rc.spearman_brown(pear(a, b)) for a, b in H_lco]
    df["rh_within"] = [rc.spearman_brown(pear(a, b)) for a, b in H_win]
    # NTC 回归：主轴 = 4 个对照构建体均值（相对总对照均值）的第 1 主成分（每半分别估、对齐后平均）
    means = np.array([[Xc[(code == k) & (r == b)].mean(0) for b in (0, 1)] for k in ctrl_ids])
    v = rc.ntc_axis(means - means.mean(0, keepdims=True))
    df["rh_lco_ntc"] = [rc.spearman_brown(pear(rc.project_out(a, v), rc.project_out(b, v))) for a, b in H_lco]
    df.to_csv(OUT / "pseudo.csv", index=False)
    lines = [f"伪扰动：{len(df)} 个（构建体内不重叠子集，大小按靶向扰动细胞数抽取，中位 {df.n_cells.median():.0f}）"]
    for col, lab in [("rh_lco", "留一构建体对照"), ("rh_lco_ntc", "留一构建体 + NTC 回归"), ("rh_within", "构建体内对照（只剩克隆共享）")]:
        x = df[col]
        lines.append(f"  {lab:<24} RH-SB 中位 {x.median():.3f}，≥0.5 {np.mean(x >= 0.5):.1%}，剂量 ρs {rc.reliability._spearman(x, df.n_cells):+.2f}")
    for c, g in df.groupby("construct"):
        lines.append(f"    {c:<20} n={len(g):>3} 留一构建体中位 {g.rh_lco.median():.3f}  构建体内中位 {g.rh_within.median():.3f}")

    # 靶向扰动的随机对半信度（对照 = 全部对照细胞的两半；去掉被扰动基因）
    c0, c1 = Xc[r == 0].mean(0), Xc[r == 1].mean(0)
    gi = {g: i for i, g in enumerate(genes)}
    out = []
    for p in tgt.index:
        ks = np.where(pert == p)[0]
        s, n = S[ks].sum(0), N[ks].sum(0)
        h0, h1 = s[0] / n[0] - c0, s[1] / n[1] - c1
        m = np.ones(len(genes), bool)
        for g in p.split("_"):
            if g in gi:
                m[gi[g]] = False
        out.append(dict(perturbation=p, combo="_" in p, n_cells=int(n.sum()), rho=rc.spearman_brown(pear(h0[m], h1[m])),
                        eff=float(np.linalg.norm((s.sum(0) / n.sum() - Xc.mean(0))[m]))))
    t = pd.DataFrame(out)
    t.to_csv(OUT / "targets.csv", index=False)
    for combo, g in t.groupby("combo"):
        lines.append(f"靶向扰动（{'组合' if combo else '单基因'}，n = {len(g)}）：RH-SB 中位 {g.rho.median():.3f}，"
                     f"四分位 [{g.rho.quantile(.25):.3f}, {g.rho.quantile(.75):.3f}]，≥0.5 {np.mean(g.rho >= 0.5):.0%}")
    txt = "\n".join(lines)
    print(txt)
    (OUT / "pseudo.txt").write_text(txt + "\n")


if __name__ == "__main__":
    main()
