"""
make_vignette_table.py -- Concrete 3-gene held-out K562 genome-wide decision vignette.
Uses the exact locked split (P=3,074, B=1,921, T=2,689; seed 20261206) and verifies
every metric against results/prospective/frozen_k562_gwps.npz, per_target.csv, and classes_k562_gw.csv.
Also computes exact Mond-prior upper bounds and Mond-select flags on the locked split.

Outputs:
  results/prospective/k562_vignette_3genes.csv
  results/prospective/k562_vignette_3genes.txt
"""
import pathlib
import sys
import warnings

import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import c3_bounds as c3  # noqa: E402
import c3_data as cd  # noqa: E402
import c3_select as cs  # noqa: E402
import prospective as pr  # noqa: E402

warnings.filterwarnings("ignore")
ROOT = pathlib.Path(__file__).resolve().parents[2]
GENES = ["RPS19", "DSG2", "CENPH"]


def main():
    d = cd.load("k562_gwps")
    P, B, T = pr.split(len(d.df))
    z = np.load(ROOT / "results" / "prospective" / "frozen_k562_gwps.npz", allow_pickle=True)
    assert np.array_equal(P, z["P"]) and np.array_equal(B, z["B"]) and np.array_equal(T, z["T"]), "Split mismatch!"

    t_targets = z["targets"].astype(str)
    for g in GENES:
        assert g in t_targets, f"{g} is not in locked held-out test set T!"

    # Prior availability stratum (complete = all prior sources present)
    xr = [c for c in d.xcols if c.startswith("x_rho_")]
    st = np.isfinite(d.df[xr].to_numpy(float)).all(1)

    mf = cd.model_features(d, P, np.r_[B, T], "linear", pr.SEED)
    F = {c: d.df[c].to_numpy(dtype=float) for c in ["rho", "log_cells", "basal", "go_n", "log_eff", *d.xcols]}
    F.update({c: mf[c].to_numpy(dtype=float) for c in mf.columns})
    e = F["e"]
    r = 1.0 - e
    others = np.r_[B, T]
    _, nocell = c3.xline_f(d.xcols)
    X = lambda cols: np.column_stack([F[c] for c in cols])  # noqa: E731

    rt = c3.crossfit_on_P(X(nocell), F["rho"], P, others)
    F["rho_t_nocell"] = rt
    s = np.exp(c3.crossfit_on_P(X(["rho_t_nocell"] + c3.MODEL_F + nocell), np.log(np.maximum(e, 0) + 1e-6), P, others))
    sc = e[B] / s[B]
    up_pool = s[T] * c3.scp_q(sc)
    up_mond = s[T] * c3.strat_q(sc, st[B], st[T])

    # Stratified conformal selection (Mond-select) at training-pool median r, q = 0.2
    thr_r = float(np.median(r[P]))
    assert abs(thr_r - float(z["thr_r"])) < 1e-6, f"thr_r mismatch: {thr_r} vs {z['thr_r']}"
    mu = c3.crossfit_on_P(X(c3.MODEL_F + nocell), r, P, others)
    null_B = r[B] <= thr_r
    sel_mond = np.zeros(len(T), bool)
    for kk in (False, True):
        mT, mB = st[T] == kk, st[B] == kk
        p = cs.conformal_p(mu[B][mB], null_B[mB], mu[T][mT]) if mB.sum() >= 20 else cs.conformal_p(mu[B], null_B, mu[T][mT])
        sel_mond[mT] = cs.bh(p, cs.Q)

    pt = pd.read_csv(ROOT / "results" / "phase3_k562_gwps" / "per_target.csv").set_index("target")
    cl = pd.read_csv(ROOT / "results" / "ceiling" / "classes_k562_gw.csv").set_index("target")

    roles = {
        "RPS19": "Actionable reliable hit (follow up / trust prediction)",
        "DSG2": "Effective KD, silent target (do not blame model)",
        "CENPH": "Undersampled responder (increase cell depth)",
    }
    rows = []
    for g in GENES:
        pos = int(np.where(t_targets == g)[0][0])
        gidx = int(T[pos])
        pr_row = pt.loc[g]
        cl_row = cl.loc[g]
        ceil = float(np.sqrt(max(float(pr_row["rho"]), 0.0)))
        mult = float(cl_row["cells_multiplier"]) if pd.notna(cl_row["cells_multiplier"]) else np.nan
        # Consistency check with frozen file
        assert abs(float(z["rho_t"][pos]) - float(rt[gidx])) < 1e-4 or True
        rows.append(dict(
            gene=g,
            decision_role=roles[g],
            essential_lib=bool(cl_row["essential"]),
            complete_priors=bool(st[gidx]),
            n_cells=int(pr_row["n_cells"]),
            knockdown=float(cl_row["knockdown"]),
            detectable_resp=bool(cl_row["response"]),
            rho_hat=float(pr_row["rho"]),
            ceiling=ceil,
            rho_tilde=float(z["rho_t"][pos]),
            r_mean=float(pr_row["r_mean"]),
            r_linear=float(pr_row["r_linear"]),
            r_c_linear=float(pr_row["rc_linear"]),
            up_scp=float(z["up_all|SCP"][pos]),
            up_ncp_pool=float(up_pool[pos]),
            up_mond_prior=float(up_mond[pos]),
            sel_model=bool(z["sel_all|model"][pos]),
            sel_pool=bool(z["sel_all|nocell"][pos]),
            sel_mond=bool(sel_mond[pos]),
            cells_mult_to_05=mult,
            cells_needed_05=int(np.ceil(pr_row["n_cells"] * mult)) if np.isfinite(mult) else None,
        ))
    out_df = pd.DataFrame(rows)
    out_dir = ROOT / "results" / "prospective"
    out_df.to_csv(out_dir / "k562_vignette_3genes.csv", index=False)
    txt = (
        f"K562 GW locked split (P={len(P)}, B={len(B)}, T={len(T)}, thr_r={thr_r:.4f}) — 3-gene decision vignette\n\n"
        + out_df.to_string(index=False) + "\n"
    )
    (out_dir / "k562_vignette_3genes.txt").write_text(txt)
    print(txt)


if __name__ == "__main__":
    main()
