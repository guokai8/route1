"""
gears_c2.py —— 阶段 3：GEARS（深度模型 + 不确定性）与均值基线、线性模型在同一 5 折划分、同一批扰动、
同一基因空间（GEARS 官方 K562 essential 预处理数据）上的 C2 分析。

输入：data/gears_k562/obs_bundle.npz、folds.json、fold{f}_seed{s}.npz（Colab 上 gears_k562_cv.py 的输出）
输出：results/gears_k562/per_target.csv，屏幕汇总（由调用方 tee 到 results/gears_k562/summary.txt）
置信度（越大越可信）
  gears_unc   GEARS 自带：exp(−平均 logvar)
  seed_agree  多个随机种子预测之间的相关（≥2 个种子时才有；集成一致性）
  norm        预测 delta（减去训练集平均 delta）的范数
  nn          −min 余弦距离(预测 delta, 该折训练扰动的观测 delta)
  ncells / basal / rho（oracle）同 k562_phase3_minimal.py
运行：.venv/bin/python -I -B code/analysis/gears_c2.py [数据目录] [输出目录]
没有 GEARS 预测（fold*_seed*.npz）时只分析均值与线性模型
"""
import json
import pathlib
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import k562_phase3_minimal as p3  # noqa: E402  复用 rowcorr / spearman / partial_spearman / augrc / sb / fit_linear

ROOT = pathlib.Path(__file__).resolve().parents[2]


def load(data_dir: pathlib.Path):
    # obs_bundle 由我们自己的 gears_k562_cv.py 生成；旧版把基因名存成 object 数组，需要 allow_pickle（只用于自产文件）
    b = np.load(data_dir / "obs_bundle.npz", allow_pickle=True)
    conds, genes = b["conds"].astype(str), b["genes"].astype(str)
    D = b["mean"].astype(np.float64) - b["ctrl"]
    H0 = b["h0"].astype(np.float64) - b["ctrl0"]
    H1 = b["h1"].astype(np.float64) - b["ctrl1"]
    folds = json.loads((data_dir / "folds.json").read_text())
    fold_of = {c: int(f) for f, v in folds.items() for c in v["test"]}
    preds = {}
    for fp in sorted(data_dir.glob("fold*_seed*.npz")):
        z = np.load(fp, allow_pickle=True)
        s = int(z["seed"])
        for c, p, u in zip(z["conds"].astype(str), z["pred"], z["unc"]):
            preds.setdefault(s, {})[c] = (p.astype(np.float64) - b["ctrl"], float(u))
    df = pd.DataFrame(dict(cond=conds, pert_gene=b["pert_gene"].astype(str), n_cells=b["n_cells"],
                           fold=[fold_of.get(c, -1) for c in conds]))
    gidx = {g: i for i, g in enumerate(genes)}
    df["gene_idx"] = [gidx.get(g, -1) for g in df.pert_gene]
    df["basal"] = [b["ctrl"][i] if i >= 0 else np.nan for i in df.gene_idx]
    return df, D, H0, H1, genes, b["ctrl"].astype(np.float64), preds


def main(data_dir, out):
    out.mkdir(parents=True, exist_ok=True)
    df, D, H0, H1, genes, ctrl, preds = load(data_dir)
    seeds = sorted(preds)
    have = np.array([all(c in preds[s] for s in seeds) for c in df.cond]) if seeds else np.zeros(len(df), bool)
    print(f"GEARS 数据：{len(df)} 个扰动条件、{len(genes)} 个基因；种子 {seeds}；有 GEARS 预测（全部种子）的 {have.sum()} 个")
    n, nG = D.shape
    mask = np.ones((n, nG), bool)
    ok_g = df.gene_idx.to_numpy() >= 0
    mask[np.where(ok_g)[0], df.gene_idx.to_numpy()[ok_g]] = False  # 去掉靶基因本身（若在基因集中）
    mu_tr = np.zeros_like(D)
    P = {"mean": np.zeros_like(D), "linear": np.full_like(D, np.nan), "gears": np.full_like(D, np.nan)}
    nn = {m: np.full(n, np.nan) for m in P}
    for f in sorted(set(df.fold) - {-1}):
        te, tr = (df.fold == f).to_numpy(), ((df.fold != f) & (df.fold >= 0)).to_numpy()
        mu = D[tr].mean(0)
        mu_tr[te], P["mean"][te] = mu, mu
        trg = tr & ok_g
        G, W, cen = p3.fit_linear(D[trg], df.gene_idx.to_numpy()[trg], ctrl)
        teg = te & ok_g
        P["linear"][teg] = (G @ W @ G[df.gene_idx.to_numpy()[teg]].T).T + cen
        for i in np.where(te & have)[0]:
            P["gears"][i] = np.mean([preds[s][df.cond[i]][0] for s in seeds], axis=0)  # 多种子取平均
        Dn = D[tr] / np.linalg.norm(D[tr], axis=1, keepdims=True)
        for m in P:
            idx = np.where(te & np.isfinite(P[m][:, 0]))[0]
            if len(idx):
                pn = P[m][idx] / np.linalg.norm(P[m][idx], axis=1, keepdims=True)
                nn[m][idx] = 1 - (pn @ Dn.T).max(1)
    df["rho"] = p3.sb(p3.rowcorr(H0, H1, mask))
    df["rho_c"] = p3.sb(p3.rowcorr(H0 - mu_tr, H1 - mu_tr, mask))
    for m in P:
        fin = np.isfinite(P[m][:, 0])
        r = np.full(n, np.nan)
        rc = np.full(n, np.nan)
        r[fin] = p3.rowcorr(P[m][fin], D[fin], mask[fin])
        if m != "mean":
            rc[fin] = p3.rowcorr(P[m][fin] - mu_tr[fin], D[fin] - mu_tr[fin], mask[fin])
        df[f"r_{m}"], df[f"rc_{m}"] = r, rc
        df[f"norm_{m}"] = np.where(fin, np.linalg.norm(np.where(mask, np.nan_to_num(P[m] - mu_tr), 0), axis=1), np.nan)
        df[f"nn_{m}"] = -nn[m]
    df["gears_unc"] = [np.mean([preds[s][c][1] for s in seeds]) if h else np.nan for c, h in zip(df.cond, have)]
    if len(seeds) >= 2:
        ag = []
        for c, h in zip(df.cond, have):
            if not h:
                ag.append(np.nan)
                continue
            ps = [preds[s][c][0] for s in seeds]
            ag.append(np.mean([np.corrcoef(ps[i], ps[j])[0, 1] for i in range(len(ps)) for j in range(i + 1, len(ps))]))
        df["seed_agree"] = ag
    df.to_csv(out / "per_target.csv", index=False)

    # 同一批扰动：所有可用模型都能评估（没有 GEARS 预测时只比较均值与线性模型）
    models = [m for m in P if np.isfinite(P[m][:, 0]).any()]
    common = np.all([np.isfinite(P[m][:, 0]) for m in models], axis=0)
    print(f"可评估的模型 {models}；全部可评估的扰动：{common.sum()} 个（线性模型需要靶基因在 {len(genes)} 个基因中）")
    print(f"信度 ρ̂ 中位 {df.rho[common].median():.3f}（≥0.5 比例 {(df.rho[common] >= 0.5).mean():.2f}）")
    for m in models:
        sub = df[common]
        print(f"  {m:<7} r 中位 {sub[f'r_{m}'].median():.3f}" + (f" | r_c 中位 {sub[f'rc_{m}'].median():.3f}" if m != "mean" else "")
              + f" | Spearman(r, ρ̂) {p3.spearman(sub[f'r_{m}'], sub.rho):.2f}")
    for m in [x for x in models if x != "mean"] + ["mean"]:
        for tcol, rel, lab in [(f"r_{m}", "rho", f"{m}，原始 r"), (f"rc_{m}", "rho_c", f"{m}，中心化 r_c")]:
            if m == "mean" and tcol.startswith("rc_"):
                continue
            sub = df[np.isfinite(P[m][:, 0]) & (df[rel] > 0.1)]  # 每个模型用它自己能评估的全部扰动
            eta = sub[tcol] / np.sqrt(sub[rel])
            conf = {"norm（预测范数）": sub[f"norm_{m}"], "nn（−NN 距离）": sub[f"nn_{m}"],
                    "ncells（细胞数）": sub.n_cells, "basal（靶基因基线表达）": sub.basal, "rho（实测信度, oracle）": sub[rel]}
            if m == "mean":
                conf.pop("norm（预测范数）")  # 均值基线的预测范数对所有扰动相同
            if m == "gears":
                conf = {"gears_unc（GEARS 不确定性）": sub.gears_unc, **conf}
                if "seed_agree" in sub:
                    conf["seed_agree（种子一致性）"] = sub.seed_agree
            print(f"\n### C2：{lab}（ρ̂ > 0.1 的 {len(sub)} 个扰动）")
            print(f"{'置信度':<26}{'ρs(C,r)':>9}{'ρs(C,η)':>9}{'偏(C,r|ρ̂)':>12}{'AUGRC(1−r)':>12}")
            for k, c in conf.items():
                ok = c.notna().to_numpy()
                if ok.sum() < 20:
                    continue
                cc, rr, rl, ee = c.to_numpy()[ok], sub[tcol].to_numpy()[ok], sub[rel].to_numpy()[ok], eta.to_numpy()[ok]
                print(f"{k:<26}{p3.spearman(cc, rr):>9.2f}{p3.spearman(cc, ee):>9.2f}{p3.partial_spearman(cc, rr, rl):>12.2f}"
                      f"{p3.augrc(cc, 1 - rr):>12.3f}")
            rnd = np.mean([p3.augrc(np.random.default_rng(i).normal(size=len(sub)), 1 - sub[tcol]) for i in range(20)])
            print(f"{'随机':<26}{'':>9}{'':>9}{'':>12}{rnd:>12.3f}")


if __name__ == "__main__":
    main(pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "data" / "gears_k562_local",
         pathlib.Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / "results" / "gears_k562")
