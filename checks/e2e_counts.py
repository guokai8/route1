"""
e2e_counts.py —— 端到端验证：计数数据模拟 → h5ad → extract_zhu_stream.py → reliability_agg.py → 与独立重复真值比较。

和 S1 的区别：表达是泊松计数（文库大小不同），经 log1p(CP10K) 归一化，估计量的高斯假设不再严格成立；
并且走完真实分析流程（提取脚本 + 聚合量上的估计量），检验代码组合是否正确。

模拟
  - 400 个基因 + TRBC1 / TRBC2 / TRAC；log 尺度效应
  - 120 个靶基因 × 2 条 guide × 80 细胞；25% 零效应；guide 效力 1.0 / 0.5（D3 情形）
  - 每条 guide（含对照 guide）20 个克隆，Dirichlet(0.8) 大小，克隆偏移 sd 0.25；每个克隆随机属于 TRBC 类别 0/1
  - TRBC 类别系统效应 sd 0.1；TRBC 计数：类别 0 只表达 TRBC2，类别 1 以 TRBC1 为主
  - 200 条非靶向 guide × 50 细胞；其中 60 条两两配成 30 个"伪靶基因"（真值 0），其余作对照
真值
  rho_redo = corr(实验 1 的合并 delta, 实验 2 的合并 delta)：两次实验的细胞、克隆、对照全部独立，效应与 guide 相同
运行：.venv/bin/python -I -B checks/e2e_counts.py   （约 1-2 分钟；中间文件写到 /Users/bioguo/project/temp/e2e）
"""
import pathlib
import subprocess
import sys

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code" / "analysis"))
import reliability_agg as ra  # noqa: E402

TMP = pathlib.Path("/Users/bioguo/project/temp/e2e")
G, N_T, CELLS_G, N_NTC, CELLS_NTC, K_CLONE = 400, 120, 80, 200, 50, 20
EFFICACY = (1.0, 0.5)


def make_params(seed=0):
    rng = np.random.default_rng(seed)
    mu = rng.normal(-1.0, 1.0, G)
    gdir = rng.normal(0, 1, G)
    gdir /= np.linalg.norm(gdir)
    eff = {}
    for t in range(N_T):
        if rng.random() < 0.25:
            eff[t] = np.zeros(G)
        else:
            spec = np.where(rng.random(G) < 0.1, rng.normal(0, 0.5, G), 0.0)
            eff[t] = rng.gamma(2.0, 0.25) * 0.3 * np.sqrt(G) * gdir / np.sqrt(G) * 3 + spec
    class_vec = rng.normal(0, 0.1, G)
    return dict(mu=mu, eff=eff, class_vec=class_vec)


def draw(params, seed):
    """一次完整实验：返回 AnnData（计数）。"""
    rng = np.random.default_rng(seed)
    blocks, guide_ids, gtypes, targets = [], [], [], []

    def cells_for(n, logeff):
        offs = rng.normal(0, 0.25, (K_CLONE, G))
        ccls = rng.integers(0, 2, K_CLONE)
        cid = rng.choice(K_CLONE, n, p=rng.dirichlet(np.full(K_CLONE, 0.8)))
        lib = rng.lognormal(np.log(3000), 0.4, n)
        logr = params["mu"] + logeff + offs[cid] + np.outer(ccls[cid], params["class_vec"])
        rate = lib[:, None] * np.exp(logr) / np.exp(params["mu"]).sum()
        Xg = rng.poisson(rate)
        cls = ccls[cid]
        trbc1 = np.where(cls == 1, rng.poisson(4, n), 0)
        trbc2 = np.where(cls == 0, rng.poisson(6, n), rng.poisson(1, n))
        trac = rng.poisson(5, n)
        return np.c_[Xg, trbc1, trbc2, trac]

    for t in range(N_T):
        for j, s in enumerate(EFFICACY):
            blocks.append(cells_for(CELLS_G, s * params["eff"][t]))
            guide_ids += [f"T{t:03d}-{j + 1}"] * CELLS_G
            gtypes += ["targeting"] * CELLS_G
            targets += [f"T{t:03d}"] * CELLS_G
    for j in range(N_NTC):
        blocks.append(cells_for(CELLS_NTC, np.zeros(G)))
        guide_ids += [f"NTC-{j:03d}"] * CELLS_NTC
        gtypes += ["non-targeting"] * CELLS_NTC
        targets += ["NTC"] * CELLS_NTC
    X = sp.csr_matrix(np.vstack(blocks).astype(np.float32))
    perm = rng.permutation(X.shape[0])  # 打乱细胞顺序，模拟真实文件中细胞按 lane 而非 guide 排列
    X = X[perm]
    genes = [f"G{i:03d}" for i in range(G)] + ["TRBC1", "TRBC2", "TRAC"]
    obs = pd.DataFrame({
        "guide_id": pd.Categorical(np.array(guide_ids)[perm]),
        "guide_type": pd.Categorical(np.array(gtypes)[perm]),
        "perturbed_gene_name": pd.Categorical(np.array(targets)[perm]),
        "lane_id": pd.Categorical(rng.choice(["L1", "L2", "L3"], X.shape[0])),
        "low_quality": np.zeros(X.shape[0], bool),
        "total_counts": np.asarray(X.sum(1)).ravel().astype(np.float32),
    }, index=[f"c{i}" for i in range(X.shape[0])])
    var = pd.DataFrame({"gene_name": pd.Categorical(genes)}, index=[f"E{i:04d}" for i in range(len(genes))])
    return ad.AnnData(X=X, obs=obs, var=var)


def run_extract(h5, out):
    cmd = [sys.executable, "-B", str(ROOT / "code" / "data" / "extract_zhu_stream.py"), str(h5), str(out),
           "--panel", str(G), "--chunk", "5000"]
    subprocess.run(cmd, check=True, capture_output=True)


def analyse(agg_path, pseudo_pairs):
    d = ra.AggData(agg_path)
    ctrl_names = {f"NTC-{j:03d}" for j in range(60, N_NTC)}
    ctrl_idx = [k for k in np.where(d.is_ctrl)[0] if d.guides[k] in ctrl_names]
    ctrl = ra.control_stats(d, ctrl_idx)
    cdiff = ra.class_diff(d, range(len(d.guides)))
    out = {}
    for t, ks in d.targets(min_guides=2).items():
        out[t] = ra.estimate_target(d, sorted(ks, key=lambda k: d.guides[k]), ctrl, cdiff)
    gi = {g: k for k, g in enumerate(d.guides)}
    for i, (a, b) in enumerate(pseudo_pairs):
        out[f"PSEUDO{i:02d}"] = ra.estimate_target(d, [gi[a], gi[b]], ctrl, cdiff)
    return out


if __name__ == "__main__":
    TMP.mkdir(parents=True, exist_ok=True)
    params = make_params(0)
    for e in (1, 2):
        draw(params, seed=100 + e).write_h5ad(TMP / f"E{e}_Rest.assigned_guide.h5ad")
        run_extract(TMP / f"E{e}_Rest.assigned_guide.h5ad", TMP / "out")
    pseudo = [(f"NTC-{2 * i:03d}", f"NTC-{2 * i + 1:03d}") for i in range(30)]
    r1 = analyse(TMP / "out" / "E1_Rest_agg.npz", pseudo)
    r2 = analyse(TMP / "out" / "E2_Rest_agg.npz", pseudo)
    null_t = {f"T{t:03d}" for t in range(N_T) if not np.any(params["eff"][t])}
    names = ["RH-SB", "G-SB", "A-naive", "A-cdh2cm"]
    rows = []
    for t in r1:
        truth = ra.pearson(r1[t]["_delta"], r2[t]["_delta"])
        truth_c = (ra.pearson(r1[t]["_delta_cdh2cm"], r2[t]["_delta_cdh2cm"])
                   if "_delta_cdh2cm" in r1[t] and "_delta_cdh2cm" in r2[t] else np.nan)
        kind = "pseudo" if t.startswith("PSEUDO") else ("null" if t in null_t else "effect")
        rows.append(dict(t=t, kind=kind, truth=truth, truth_c=truth_c, **{m: r1[t][m] for m in names}))
    df = pd.DataFrame(rows)
    eff = df[df.kind == "effect"]
    print(f"有效应靶基因 {len(eff)} 个 | 真值 rho_redo 中位 {eff.truth.median():.3f}（范围 {eff.truth.min():.2f}-{eff.truth.max():.2f}）"
          f" | A-cdh2cm 版 delta 的真值中位 {eff.truth_c.median():.3f}")
    print(f"{'估计量':<10}{'偏差中位':>9}{'RMSE':>8}{'与真值 Spearman':>16}{'零效应靶基因中位':>17}{'伪靶基因中位':>13}{'伪靶基因ρ̂≥0.5':>15}")
    for m in names:
        tr = eff.truth_c if m == "A-cdh2cm" else eff.truth
        ok = np.isfinite(eff[m]) & np.isfinite(tr)
        bias = np.median(eff[m][ok] - tr[ok])
        rmse = np.sqrt(np.mean((eff[m][ok] - tr[ok]) ** 2))
        sp_ = pd.Series(eff[m][ok]).corr(pd.Series(tr[ok]), method="spearman")
        nl = df[df.kind == "null"][m]
        ps = df[df.kind == "pseudo"][m]
        print(f"{m:<10}{bias:>+9.3f}{rmse:>8.3f}{sp_:>16.2f}{nl.median():>17.3f}{ps.median():>13.3f}{(ps >= 0.5).mean():>15.2f}")
    df.to_csv(ROOT / "checks" / "e2e_counts_results.csv", index=False)
