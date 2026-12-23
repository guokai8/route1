"""
prospective_tcell.py -- Pre-registered held-out validation v2 (prereg/PROTOCOL_v2_tcell.md).
Target: Zhu et al. 2026 primary human CD4+ T cells (D1_Rest, clone-disjoint TRBC reliability).
Cross-line priors: all 6 cancer CRISPRi screens ONLY (zero T-cell priors).
Primary methods: Mond-prior (prior-stratified conformal bounds) & Mond-select (prior-stratified BH selection).
Cross-donor ceiling validation: D1_Rest vs D2_Rest comparing clone-disjoint TRBC vs random-half reliability.

Modes:
  leaktest   Verify all frozen outputs are bit-identical with and without masking T (uses D1_Rest synthetic? NO: uses k562!)
  freeze     Load D1_Rest, immediately blind T, compute & save frozen outputs + SHA-256
  unblind    Verify SHA-256, evaluate E1-E4 endpoints once, and run E5 cross-donor ceiling check (D1 vs D2)
  resplits   Secondary: 30 random re-splits on D1_Rest (only run after unblind!)
"""
import dataclasses
import hashlib
import pathlib
import sys
import warnings

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import c3_bounds as c3  # noqa: E402
import c3_data as cd  # noqa: E402
import c3_select as cs  # noqa: E402
import k562_phase3_minimal as p3  # noqa: E402

warnings.filterwarnings("ignore")
ROOT = pathlib.Path(__file__).resolve().parents[2]
ZHU_DIR = ROOT / "data" / "zhu2026" / "extract"
OUT = ROOT / "results" / "prospective_tcell"
PREREG = ROOT / "prereg"

SEED = 20261223
FRAC_P, FRAC_B = 0.40, 0.25
TRIAGE = 0.1
INFO = 0.8
MIN_CLS_CELLS = 5
N_BOOT = 2000
CANCER_SOURCES = ["k562", "rpe1", "hepg2", "jurkat", "hct116_gw", "hek293t_gw"]
METHODS = ["SCP", "NCP-model", "NCP-nocell", "Mond-prior", "Rob2-prior", "Mond-scale-prior"]


def sha256(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def split(n: int):
    idx = np.random.default_rng(SEED).permutation(n)
    nP, nB = int(round(FRAC_P * n)), int(round(FRAC_B * n))
    return np.sort(idx[:nP]), np.sort(idx[nP:nP + nB]), np.sort(idx[nP + nB:])


def load_tcell(name: str = "D1_Rest", with_priors: bool = True):
    """Load Zhu agg npz using clone-disjoint TRBC classes (0=TRBC2-only, 1=TRBC1-dominant)."""
    z = np.load(ZHU_DIR / f"{name}_agg.npz", allow_pickle=False)
    S = z["S"].astype(np.float64)        # (guides, 6, G): cls*2 + r
    N = z["N"].astype(np.int64)          # (guides, 6)
    gtype = z["guide_type"].astype(str)
    gtgt = z["guide_target"].astype(str)
    genes = z["panel_genes"].astype(str)
    is_ntc = np.char.find(np.char.lower(gtype), "non") >= 0
    gidx = {g: i for i, g in enumerate(genes)}

    # Group targeting guides by gene
    S_c0 = S[:, 0] + S[:, 1]
    S_c1 = S[:, 2] + S[:, 3]
    N_c0 = N[:, 0] + N[:, 1]
    N_c1 = N[:, 2] + N[:, 3]
    # Also random halves within classified cells (for descriptive comparison in E5 only)
    S_r0 = S[:, 0] + S[:, 2]
    S_r1 = S[:, 1] + S[:, 3]
    N_r0 = N[:, 0] + N[:, 2]
    N_r1 = N[:, 1] + N[:, 3]

    # Control means
    ctrl_c0 = S_c0[is_ntc].sum(0) / max(N_c0[is_ntc].sum(), 1)
    ctrl_c1 = S_c1[is_ntc].sum(0) / max(N_c1[is_ntc].sum(), 1)
    ctrl_r0 = S_r0[is_ntc].sum(0) / max(N_r0[is_ntc].sum(), 1)
    ctrl_r1 = S_r1[is_ntc].sum(0) / max(N_r1[is_ntc].sum(), 1)
    baseline = 0.5 * (ctrl_c0 + ctrl_c1)

    tmap = {}
    for k in np.where(~is_ntc)[0]:
        t = gtgt[k]
        if t in gidx:
            tmap.setdefault(t, []).append(k)
    targets = []
    H0_list, H1_list, R0_list, R1_list = [], [], [], []
    n0_list, n1_list, nr0_list, nr1_list = [], [], [], []
    for t in sorted(tmap):
        ks = tmap[t]
        nc0 = int(N_c0[ks].sum())
        nc1 = int(N_c1[ks].sum())
        if nc0 < MIN_CLS_CELLS or nc1 < MIN_CLS_CELLS:
            continue
        nr0 = int(N_r0[ks].sum())
        nr1 = int(N_r1[ks].sum())
        H0_list.append(S_c0[ks].sum(0) / nc0 - ctrl_c0)
        H1_list.append(S_c1[ks].sum(0) / nc1 - ctrl_c1)
        R0_list.append(S_r0[ks].sum(0) / max(nr0, 1) - ctrl_r0)
        R1_list.append(S_r1[ks].sum(0) / max(nr1, 1) - ctrl_r1)
        targets.append(t)
        n0_list.append(nc0)
        n1_list.append(nc1)
        nr0_list.append(nr0)
        nr1_list.append(nr1)

    H0 = np.asarray(H0_list, dtype=np.float64)
    H1 = np.asarray(H1_list, dtype=np.float64)
    R0 = np.asarray(R0_list, dtype=np.float64)
    R1 = np.asarray(R1_list, dtype=np.float64)
    D = 0.5 * (H0 + H1)  # class-balanced response
    n = len(targets)
    gi = np.array([gidx[t] for t in targets], dtype=int)
    mask = np.ones((n, len(genes)), dtype=bool)
    mask[np.arange(n), gi] = False

    rho_half = p3.rowcorr(H0, H1, mask)
    rho = p3.sb(rho_half)
    rho_rand = p3.sb(p3.rowcorr(R0, R1, mask))
    n_cells = np.array(n0_list) + np.array(n1_list)

    df = pd.DataFrame({
        "target": targets,
        "gene_idx": gi,
        "n_cells": n_cells,
        "n_cells0": np.array(n0_list),
        "n_cells1": np.array(n1_list),
        "basal": baseline[gi],
        "rho_half": rho_half,
        "rho": rho,
        "rho_rand": rho_rand,
    })
    ok = np.isfinite(df.rho.to_numpy())
    df, D, H0, H1, mask = df[ok].reset_index(drop=True), D[ok], H0[ok], H1[ok], mask[ok]
    R0, R1 = R0[ok], R1[ok]
    df["delta_norm"] = np.linalg.norm(np.where(mask, D, 0.0), axis=1)
    df["log_eff"] = np.log(np.maximum(df.delta_norm, 1e-12))
    df["log_cells"] = np.log(df.n_cells)

    if with_priors:
        xf = cd.xline_features(df.target.tolist(), CANCER_SOURCES)
        xcols = tuple(xf.columns)
        df = pd.concat([df, xf], axis=1)
        go = cd.go_sets(df.target)
        df["go_n"] = np.log1p([len(g) for g in go])
        J = cd.go_jaccard(go)
    else:
        xcols, J, go = (), np.zeros((len(df), len(df))), tuple(frozenset() for _ in range(len(df)))

    data = cd.Data(name=f"zhu_{name}", xcols=xcols, df=df, D=D, H0=H0, H1=H1, mask=mask, baseline=baseline, J=J, go=go)
    return data, genes, R0, R1


def blind(d: cd.Data, T: np.ndarray) -> cd.Data:
    D, H0, H1 = d.D.copy(), d.H0.copy(), d.H1.copy()
    D[T] = H0[T] = H1[T] = np.nan
    df = d.df.copy()
    for col in ("rho", "rho_half", "rho_rand", "delta_norm", "log_eff"):
        if col in df.columns:
            df.loc[T, col] = np.nan
    return dataclasses.replace(d, D=D, H0=H0, H1=H1, df=df)


def strat_bh_select(mu_B, null_B, st_B, mu_T, st_T, q=0.2):
    sel = np.zeros(len(mu_T), dtype=bool)
    for k in (False, True):
        mT = st_T == k
        if not mT.any():
            continue
        mB = st_B == k
        p = cs.conformal_p(mu_B[mB], null_B[mB], mu_T[mT]) if mB.sum() >= c3.MIN_STRATUM else cs.conformal_p(mu_B, null_B, mu_T[mT])
        sel[mT] = cs.bh(p, q)
    return sel


def freeze_core(d: cd.Data, P, B, T) -> dict:
    gi = d.df.gene_idx.to_numpy()
    G, W, b = p3.fit_linear(d.D[P], gi[P], d.baseline)
    BT = np.r_[B, T]
    pred = (G @ W @ G[gi[BT]].T).T + b
    mf = cd.model_features(d, P, BT, "linear", SEED)
    e_B = 1.0 - p3.rowcorr(pred[:len(B)], d.D[B], d.mask[B])
    assert np.allclose(e_B, mf.e.to_numpy(float)[B]), "Frozen prediction error mismatch on B"

    F0 = {c: d.df[c].to_numpy(dtype=float) for c in ["rho", "log_cells", "basal", "go_n", "log_eff", *d.xcols]}
    F0.update({c: mf[c].to_numpy(dtype=float) for c in mf.columns})
    st = c3.prior_strata(F0, d.xcols)
    rng = np.random.default_rng(SEED + 1)

    F = dict(F0)
    ups, _ = c3.bounds(F, P, B, T, rng.permutation(len(T)), d.xcols)
    rt = F["rho_t_nocell"]
    out = dict(
        P=P, B=B, T=T,
        targets=d.df.target.to_numpy()[T].astype(str),
        strata_T=st[T].astype(bool),
        strata_B=st[B].astype(bool),
        pred=pred[len(B):].astype(np.float32),
        rho_t=rt[T],
        **{f"up_all|{k}": ups[k] for k in METHODS},
    )

    _, nocell = c3.xline_f(d.xcols)
    r = 1.0 - F0["e"]
    thr_r = float(np.median(r[P]))
    out["thr_r"] = np.array(thr_r)

    def run_select(Bx, Tx):
        res = {}
        for name, cols in {"model": c3.MODEL_F, "nocell": c3.MODEL_F + nocell}.items():
            mu = c3.crossfit_on_P(np.column_stack([F0[c] for c in cols]), r, P, np.r_[Bx, Tx])
            null_B = r[Bx] <= thr_r
            res[f"{name}_pool"] = cs.bh(cs.conformal_p(mu[Bx], null_B, mu[Tx]), cs.Q)
            if name == "nocell":
                res["nocell_mond"] = strat_bh_select(mu[Bx], null_B, st[Bx], mu[Tx], st[Tx], cs.Q)
        return res

    for k, v in run_select(B, T).items():
        out[f"sel_all|{k}"] = v

    keep_B, keep_T = rt[B] > TRIAGE, rt[T] > TRIAGE
    Bs, Ts = B[keep_B], T[keep_T]
    out["triage"] = keep_T
    ups_s, _ = c3.bounds(dict(F0), P, Bs, Ts, rng.permutation(len(Ts)), d.xcols)
    for k in METHODS:
        out[f"up_tri|{k}"] = ups_s[k]
    for k, v in run_select(Bs, Ts).items():
        out[f"sel_tri|{k}"] = v
    return out


def leaktest():
    """Verify bit-identical frozen outputs with and without masking T on K562 essential."""
    full = cd.load("k562")
    P, B, T = split(len(full.df))
    a = freeze_core(full, P, B, T)
    b = freeze_core(blind(full, T), P, B, T)
    bad = [k for k in a if not np.array_equal(np.asarray(a[k]), np.asarray(b[k]), equal_nan=np.asarray(a[k]).dtype.kind == "f")]
    print(f"leaktest k562: {len(a)} frozen outputs; P={len(P)}, B={len(B)}, T={len(T)}; mismatch={bad or 'NONE'}")
    assert not bad, f"Leak detected: {bad}"


def freeze():
    OUT.mkdir(parents=True, exist_ok=True)
    full, _, _, _ = load_tcell("D1_Rest", with_priors=True)
    P, B, T = split(len(full.df))
    d = blind(full, T)
    del full
    out = freeze_core(d, P, B, T)
    path = OUT / "frozen_tcell_d1.npz"
    np.savez_compressed(path, **out)
    digest = sha256(path)
    (OUT / "frozen_tcell_d1.sha256").write_text(f"{digest}  {path.name}\n")
    (PREREG / "FROZEN_v2_tcell.sha256").write_text(f"{digest}  {path.name}\n")
    st_T = out["strata_T"]
    st_B = out["strata_B"]
    print(f"FROZEN D1_Rest: n={len(d.df)} | P={len(P)}, B={len(B)} (comp={st_B.sum()}), "
          f"T={len(T)} (comp={st_T.sum()}, triaged={int(out['triage'].sum())})")
    print(f"SHA-256: {digest}")


def cross_donor_ceiling():
    """E5: Cross-donor ceiling validation D1_Rest vs D2_Rest (clone-disjoint TRBC vs random-half)."""
    d1, g1, R0_1, R1_1 = load_tcell("D1_Rest", with_priors=False)
    d2, g2, R0_2, R1_2 = load_tcell("D2_Rest", with_priors=False)
    common_g = sorted(set(g1) & set(g2))
    pos1 = pd.Index(g1).get_indexer(common_g)
    pos2 = pd.Index(g2).get_indexer(common_g)
    shared = sorted(set(d1.df.target) & set(d2.df.target))
    ia = d1.df.reset_index().set_index("target").loc[shared, "index"].to_numpy()
    ib = d2.df.reset_index().set_index("target").loc[shared, "index"].to_numpy()
    mask = np.ones((len(shared), len(common_g)), dtype=bool)
    gpos = pd.Index(common_g).get_indexer(shared)
    for i, gp in enumerate(gpos):
        if gp >= 0:
            mask[i, gp] = False

    # Clone-disjoint TRBC reliability & response
    Da, Db = d1.D[ia][:, pos1], d2.D[ib][:, pos2]
    r_cross = p3.rowcorr(Da, Db, mask)
    ra_trbc = p3.sb(p3.rowcorr(d1.H0[ia][:, pos1], d1.H1[ia][:, pos1], mask))
    rb_trbc = p3.sb(p3.rowcorr(d2.H0[ib][:, pos2], d2.H1[ib][:, pos2], mask))
    exp_trbc = np.sqrt(np.clip(ra_trbc, 0, 1) * np.clip(rb_trbc, 0, 1))

    # Random-half reliability (clonally inflated)
    ra_rand = p3.sb(p3.rowcorr(R0_1[ia][:, pos1], R1_1[ia][:, pos1], mask))
    rb_rand = p3.sb(p3.rowcorr(R0_2[ib][:, pos2], R1_2[ib][:, pos2], mask))
    exp_rand = np.sqrt(np.clip(ra_rand, 0, 1) * np.clip(rb_rand, 0, 1))

    df_cd = pd.DataFrame({
        "target": shared, "r_cross": r_cross,
        "rho_trbc_d1": ra_trbc, "rho_trbc_d2": rb_trbc, "exp_trbc": exp_trbc,
        "rho_rand_d1": ra_rand, "rho_rand_d2": rb_rand, "exp_rand": exp_rand,
    })
    df_cd.to_csv(OUT / "cross_donor_ceiling.csv", index=False)

    res = {}
    for lab, ec in [("clone_disjoint_TRBC", "exp_trbc"), ("random_half_inflated", "exp_rand")]:
        x, y = df_cd[ec].to_numpy(), df_cd["r_cross"].to_numpy()
        ok = np.isfinite(x) & np.isfinite(y)
        x, y = x[ok], y[ok]
        slope, intercept = np.polyfit(x, y, 1)
        pr_r = float(np.corrcoef(x, y)[0, 1])
        frac_exceed = float((y > x + 0.05).mean())
        frac_below = float((y < x - 0.15).mean())
        res[lab] = dict(n=int(ok.sum()), slope=float(slope), intercept=float(intercept),
                        pearson=pr_r, med_exp=float(np.median(x)), med_obs=float(np.median(y)),
                        frac_gt_005=frac_exceed, frac_lt_m015=frac_below)
    return res


def unblind():
    path = OUT / "frozen_tcell_d1.npz"
    want = (OUT / "frozen_tcell_d1.sha256").read_text().split()[0]
    assert sha256(path) == want, "Frozen hash mismatch!"
    z = np.load(path, allow_pickle=False)
    d, _, _, _ = load_tcell("D1_Rest", with_priors=True)
    P, B, T = split(len(d.df))
    assert np.array_equal(T, z["T"]) and list(d.df.target.to_numpy()[T]) == list(z["targets"])
    e = 1.0 - p3.rowcorr(z["pred"].astype(float), d.D[T], d.mask[T])
    rho = d.df.rho.to_numpy()[T]
    rho_rand = d.df.rho_rand.to_numpy()[T]
    rt = z["rho_t"]
    st = z["strata_T"].astype(bool)
    tri = z["triage"].astype(bool)
    thr_r = float(z["thr_r"])

    rho_s = float(spearmanr(rt, rho)[0])
    rng = np.random.default_rng(SEED + 2)
    lines = [
        f"Zhu D1_Rest Primary Human CD4+ T cells UNBLINDED | SHA-256={want}",
        f"P={len(P)}, B={len(B)} (comp={int(z['strata_B'].sum())}), T={len(T)} (comp={int(st.sum())}, triaged={int(tri.sum())})",
        f"Measured clone-disjoint rho_trbc median={np.median(rho):.3f} (random-half rho_rand median={np.median(rho_rand):.3f})",
        f"Linear model median r on T={np.median(1 - e):.3f} | Spearman(rho_tilde, rho_trbc)={rho_s:.3f}",
    ]

    res = {}
    for tag, ix, key in [("ALL", np.arange(len(T)), "all"), ("TRIAGED (rho_tilde>0.1)", np.where(tri)[0], "tri")]:
        ee, rr, ss = e[ix], rho[ix], st[ix]
        edges = np.quantile(rr, [1 / 3, 2 / 3])
        tb = np.digitize(rr, edges)
        boot = [rng.integers(0, len(ix), len(ix)) for _ in range(N_BOOT)]
        lines.append(f"\n### {tag} (n={len(ix)}, comp={int(ss.sum())}, incomp={int((~ss).sum())})")
        lines.append(f"{'Method':<18}{'Marginal':>10}{'Low1/3':>10}{'Comp':>10}{'Incomp':>10}{'Info<0.8':>10}{'MedU':>8}{'AUGRC':>8}")
        for m in METHODS:
            u = z[f"up_{key}|{m}"]
            cov = ee <= u
            marg = float(cov.mean())
            low = float(cov[tb == 0].mean())
            c_cov = float(cov[ss].mean()) if ss.any() else np.nan
            ic_cov = float(cov[~ss].mean()) if (~ss).any() else np.nan
            inf = float((u < INFO).mean())
            med_u = float(np.median(u[np.isfinite(u)]))
            ag = float(p3.augrc(-u, ee))
            # Bootstrap CI for key metrics
            b_marg = np.array([cov[bi].mean() for bi in boot])
            b_low = np.array([cov[bi][tb[bi] == 0].mean() for bi in boot])
            res[(key, m)] = dict(marg=marg, low=low, comp=c_cov, incomp=ic_cov, info=inf,
                                 lo_marg=float(np.nanpercentile(b_marg, 2.5)), hi_marg=float(np.nanpercentile(b_marg, 97.5)),
                                 lo_low=float(np.nanpercentile(b_low, 2.5)), hi_low=float(np.nanpercentile(b_low, 97.5)))
            lines.append(f"{m:<18}{marg:>10.3f}{low:>10.3f}{c_cov:>10.3f}{ic_cov:>10.3f}{inf:>10.3f}{med_u:>8.3f}{ag:>8.3f}")

        good = (1.0 - ee) > thr_r
        for sname in ("model_pool", "nocell_pool", "nocell_mond"):
            sel = z[f"sel_{key}|{sname}"].astype(bool)
            fdp_a = float((~good[sel]).mean()) if sel.any() else 0.0
            pow_a = float((sel & good).sum() / max(good.sum(), 1))
            sc, sic = sel & ss, sel & (~ss)
            fdp_c = float((~good[sc]).mean()) if sc.any() else np.nan
            fdp_ic = float((~good[sic]).mean()) if sic.any() else np.nan
            res[(key, "sel", sname)] = dict(fdp=fdp_a, power=pow_a, n_sel=int(sel.sum()),
                                            fdp_c=fdp_c, n_c=int(sc.sum()), fdp_ic=fdp_ic, n_ic=int(sic.sum()))
            lines.append(f"  Select {sname:<12}: FDP={fdp_a:.3f} power={pow_a:.3f} n={int(sel.sum())} | "
                         f"comp FDP={fdp_c:.3f} (n={int(sc.sum())}) | incomp FDP={fdp_ic:.3f} (n={int(sic.sum())})")

    # E5 cross-donor ceiling
    cd_res = cross_donor_ceiling()
    lines.append("\n### E5 Cross-donor ceiling validation (D1_Rest vs D2_Rest)")
    for lab, v in cd_res.items():
        lines.append(f"  {lab:<22}: n={v['n']} slope={v['slope']:.3f} r={v['pearson']:.3f} "
                     f"med_exp={v['med_exp']:.3f} med_obs={v['med_obs']:.3f} "
                     f"frac>exp+0.05={v['frac_gt_005']:.3f} frac<exp-0.15={v['frac_lt_m015']:.3f}")

    # Endpoints check
    m_all = res[("all", "Mond-prior")]
    m_tri = res[("tri", "Mond-prior")]
    s_tri = res[("tri", "SCP")]
    sm = res[("all", "sel", "nocell_mond")]
    smod = res[("all", "sel", "model_pool")]
    c_ok = (sm["n_c"] < 10 or sm["fdp_c"] <= 0.25) and (sm["n_ic"] < 10 or sm["fdp_ic"] <= 0.25)
    e5_slope = cd_res["clone_disjoint_TRBC"]["slope"]
    ends = [
        ("E1 Spearman(rho_tilde, rho_trbc) >= 0.35", rho_s >= 0.35, f"{rho_s:.3f}"),
        ("E2 Mond-prior marg>=0.87 & both strata>=0.85", m_all["marg"] >= 0.87 and m_all["comp"] >= 0.85 and m_all["incomp"] >= 0.85,
         f"marg={m_all['marg']:.3f}, comp={m_all['comp']:.3f}, incomp={m_all['incomp']:.3f}"),
        ("E3 Triaged Mond-prior low1/3>=0.85 & >=SCP+0.03", m_tri["low"] >= 0.85 and (m_tri["low"] - s_tri["low"]) >= 0.03,
         f"{m_tri['low']:.3f} vs SCP {s_tri['low']:.3f}"),
        ("E4 Mond-select FDP<=0.25 (all & strata) & pow>=2x model", sm["fdp"] <= 0.25 and c_ok and sm["power"] >= 2 * smod["power"],
         f"FDP={sm['fdp']:.3f} (comp={sm['fdp_c']:.3f}, incomp={sm['fdp_ic']:.3f}), pow={sm['power']:.3f} vs {smod['power']:.3f}"),
        ("E5 Cross-donor TRBC ceiling slope in [0.75, 1.15]", 0.75 <= e5_slope <= 1.15,
         f"slope={e5_slope:.3f} (rand_half slope={cd_res['random_half_inflated']['slope']:.3f})"),
    ]
    lines.append("\n### PRE-SPECIFIED ENDPOINTS")
    for name, ok, val in ends:
        lines.append(f"  [{'PASS' if ok else 'FAIL'}] {name}: {val}")

    txt = "\n".join(lines) + "\n"
    (OUT / "unblind_tcell_d1.txt").write_text(txt)
    print(txt, flush=True)


def resplits(n_reps=30):
    d, _, _, _ = load_tcell("D1_Rest", with_priors=True)
    _, nocell = c3.xline_f(d.xcols)
    rng = np.random.default_rng(20261226)
    n = len(d.df)
    nP, nB = int(round(FRAC_P * n)), int(round(FRAC_B * n))
    rows = []
    for rep in range(n_reps):
        perm = rng.permutation(n)
        P, B, T = np.sort(perm[:nP]), np.sort(perm[nP:nP + nB]), np.sort(perm[nP + nB:])
        mf = cd.model_features(d, P, np.r_[B, T], "linear", 500 + rep)
        F = {c: d.df[c].to_numpy(dtype=float) for c in ["rho", "log_cells", "basal", "go_n", "log_eff", *d.xcols]}
        F.update({c: mf[c].to_numpy(dtype=float) for c in mf.columns})
        st = c3.prior_strata(F, d.xcols)
        ups, _ = c3.bounds(dict(F), P, B, T, rng.permutation(len(T)), d.xcols)
        e, rho = F["e"][T], F["rho"][T]
        tb = np.digitize(rho, np.quantile(rho, [1 / 3, 2 / 3]))
        for m in ("SCP", "NCP-nocell", "Mond-prior", "Rob2-prior"):
            cov = e <= ups[m]
            rows.append(dict(rep=rep, kind="bounds", method=m, marg=cov.mean(), low=cov[tb == 0].mean(),
                             comp=cov[st[T]].mean(), incomp=cov[~st[T]].mean(), info=(ups[m] < INFO).mean()))
        r = 1.0 - F["e"]
        thr = float(np.median(r[P]))
        good = r[T] > thr
        null_B = r[B] <= thr
        mu = c3.crossfit_on_P(np.column_stack([F[c] for c in c3.MODEL_F + nocell]), r, P, np.r_[B, T])
        for sname, sel in [("pooled", cs.bh(cs.conformal_p(mu[B], null_B, mu[T]), cs.Q)),
                           ("mond_select", strat_bh_select(mu[B], null_B, st[B], mu[T], st[T], cs.Q))]:
            rows.append(dict(rep=rep, kind="select", method=sname,
                             fdp=(~good[sel]).mean() if sel.any() else 0.0,
                             power=(sel & good).sum() / max(good.sum(), 1),
                             fdp_comp=(~good[sel & st[T]]).mean() if (sel & st[T]).any() else np.nan,
                             fdp_incomp=(~good[sel & ~st[T]]).mean() if (sel & ~st[T]).any() else np.nan))
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "tcell_resplits_30.csv", index=False)
    print(df.groupby(["kind", "method"]).mean(numeric_only=True).to_string())


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "leaktest"
    {"leaktest": leaktest, "freeze": freeze, "unblind": unblind, "resplits": resplits}[mode]()
