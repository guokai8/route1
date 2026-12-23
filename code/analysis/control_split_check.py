"""
control_split_check.py —— 对照拆分检查（Nicol et al. 2026）：预测用对照半 0、观测用对照半 1，二者不共享对照噪声。
均值基线 + 5 折，比较共享对照 r 与拆分对照 r，以及二者与 ρ̂ 的 Spearman 相关。
运行：.venv/bin/python -I -B code/analysis/control_split_check.py > results/c3/control_split_check.txt
"""
import sys
import numpy as np
import pandas as pd
sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
import k562_phase3_minimal as p3

PATHS = {"K562": "data/replogle2022/k562ess/k562ess_agg.npz", "RPE1": "data/scperturb_agg/rpe1_replogle_agg.npz",
         "HepG2": "data/scperturb_agg/hepg2_nadig_agg.npz", "Jurkat": "data/scperturb_agg/jurkat_nadig_agg.npz"}
for name, path in PATHS.items():
    z = np.load(path, allow_pickle=True)
    S, N = z["S"].astype(float), z["N"].astype(int)
    tgt, genes = z["guide_target"].astype(str), z["genes"].astype(str)
    ctrl = tgt == "non-targeting"
    c0 = S[ctrl, 0].sum(0) / N[ctrl, 0].sum()
    c1 = S[ctrl, 1].sum(0) / N[ctrl, 1].sum()
    call = S[ctrl].sum((0, 1)) / N[ctrl].sum()
    gidx = {g: i for i, g in enumerate(genes)}
    names = [t for t in sorted(set(tgt[~ctrl])) if t in gidx]
    M, H0, H1 = [], [], []
    for t in names:
        ks = np.where(tgt == t)[0]
        s, n = S[ks].sum(0), N[ks].sum(0)
        M.append(s.sum(0) / n.sum())
        with np.errstate(invalid="ignore", divide="ignore"):
            H0.append(s[0] / n[0] - c0); H1.append(s[1] / n[1] - c1)
    M, H0, H1 = map(np.array, (M, H0, H1))
    ok = np.isfinite(H0).all(1) & np.isfinite(H1).all(1)
    M, H0, H1 = M[ok], H0[ok], H1[ok]
    gi = np.array([gidx[t] for t, k in zip(names, ok) if k])
    n = len(M)
    mask = np.ones(M.shape, bool); mask[np.arange(n), gi] = False
    rho = p3.sb(p3.rowcorr(H0, H1, mask))
    fold = np.random.default_rng(p3.SEED).permutation(n) % p3.N_FOLD
    r_shared, r_split = np.zeros(n), np.zeros(n)
    for f in range(p3.N_FOLD):
        tr, te = fold != f, fold == f
        pred_sh = (M[tr] - call).mean(0); pred_sp = (M[tr] - c0).mean(0)
        r_shared[te] = p3.rowcorr(np.tile(pred_sh, (te.sum(), 1)), M[te] - call, mask[te])
        r_split[te] = p3.rowcorr(np.tile(pred_sp, (te.sum(), 1)), M[te] - c1, mask[te])
    keep = np.isfinite(rho)
    print(f"{name}: n={keep.sum()}  中位 r 共享 {np.median(r_shared):.3f} / 拆分 {np.median(r_split):.3f}；"
          f"Spearman(r, ρ̂) 共享 {p3.spearman(r_shared[keep], rho[keep]):.2f} / 拆分 {p3.spearman(r_split[keep], rho[keep]):.2f}；"
          f"Spearman(r 共享, r 拆分) {p3.spearman(r_shared, r_split):.3f}")
