"""
gw_roi_analysis.py -- Genome-wide practical utility & experimental budget ROI:
1. Physical ceiling cap on any honest calibrator (frac sqrt(rho_hat) > 0.5 and > 0.2).
2. Pre-screening triage ROI on K562 GW locked test (T=2,689): recall of r>0.5, r>0.3,
   and detectable responders inside triaged (rho_tilde > 0.1) and Mond-select sets.
3. Targeted re-sequencing / depth-allocation ROI across K562, HCT116*, and HEK293T* GW:
   extra cells needed to boost ONLY undersampled responders (detectable & 0 < rho_hat < 0.25)
   to ceiling 0.5 versus uniformly scaling the entire screen by the median multiplier.

Outputs:
  results/ceiling/gw_roi_summary.csv
  results/ceiling/gw_roi_summary.txt
"""
import pathlib
import sys

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code" / "analysis"))


def main():
    rows = []
    txt = ["=== Genome-wide practical utility & experimental budget ROI ===\n"]

    # Part 1 & 3: Depth-allocation ROI across all 3 GW screens
    for label, fn in [
        ("K562 GW", "classes_k562_gw.csv"),
        ("HCT116 GW*", "classes_hct116_gw.csv"),
        ("HEK293T GW*", "classes_hek293t_gw.csv"),
    ]:
        df = pd.read_csv(ROOT / "results" / "ceiling" / fn)
        n_tot = len(df)
        ceil = np.sqrt(np.maximum(df["rho"].to_numpy(float), 0.0))
        nc = df["n_cells"].to_numpy(float)
        resp = df["response"].astype(bool).to_numpy()
        frac_gt05 = float(np.mean(ceil > 0.5))
        frac_gt02 = float(np.mean(ceil > 0.2))
        under = resp & (df["rho"].to_numpy(float) > 0) & (df["rho"].to_numpy(float) < 0.25)
        k_req = np.where(under, (1.0 - df["rho"].to_numpy(float)) / (3.0 * np.maximum(df["rho"].to_numpy(float), 1e-12)), 1.0)
        k_med = float(np.median(k_req[under])) if under.any() else 1.0
        total_cells = float(np.nansum(nc))
        extra_targeted = float(np.nansum(np.maximum(k_req[under] - 1.0, 0.0) * nc[under]))
        extra_uniform = float(np.maximum(k_med - 1.0, 0.0) * total_cells)
        savings_pct = 100.0 * (1.0 - extra_targeted / max(extra_uniform, 1e-9))
        # Also compare extra cells vs scaling whole screen by 2x
        extra_2x = total_cells
        frac_of_screen_extra = 100.0 * extra_targeted / max(total_cells, 1e-9)
        rows.append(dict(
            screen=label, n_targets=n_tot,
            frac_ceil_gt_05=frac_gt05, frac_ceil_gt_02=frac_gt02,
            n_detectable=int(resp.sum()), frac_detectable=float(resp.mean()),
            n_undersampled_resp=int(under.sum()), frac_undersampled_resp=float(under.mean()),
            med_cells_mult=k_med,
            total_cells_M=total_cells / 1e6,
            extra_targeted_cells_M=extra_targeted / 1e6,
            extra_uniform_medmult_M=extra_uniform / 1e6,
            extra_pct_of_screen=frac_of_screen_extra,
            savings_vs_uniform_pct=savings_pct,
            savings_vs_2x_pct=100.0 * (1.0 - extra_targeted / max(extra_2x, 1e-9)),
        ))
        txt.append(
            f"{label}: n={n_tot:,} | ceil>0.5={100*frac_gt05:.1f}% | ceil>0.2={100*frac_gt02:.1f}% | "
            f"det={resp.sum():,} ({100*resp.mean():.1f}%) | undersampled_resp={under.sum():,} ({100*under.mean():.1f}%) | "
            f"med_mult={k_med:.2f}x | total={total_cells/1e6:.2f}M cells | "
            f"targeted_extra={extra_targeted/1e6:.3f}M ({frac_of_screen_extra:.1f}% of screen) vs "
            f"uniform_medmult_extra={extra_uniform/1e6:.3f}M -> SAVINGS={savings_pct:.1f}% (vs uniform 2x: {100*(1-extra_targeted/extra_2x):.1f}%)"
        )

    # Part 2: Pre-screening triage ROI on K562 GW locked test (T=2,689)
    z = np.load(ROOT / "results" / "prospective" / "frozen_k562_gwps.npz", allow_pickle=True)
    pt = pd.read_csv(ROOT / "results" / "phase3_k562_gwps" / "per_target.csv").set_index("target")
    cl = pd.read_csv(ROOT / "results" / "ceiling" / "classes_k562_gw.csv").set_index("target")
    t_names = z["targets"].astype(str)
    tri = z["triage"].astype(bool)
    sel_pool = z["sel_all|nocell"].astype(bool)
    r_lin = pt.loc[t_names, "r_linear"].to_numpy(float)
    resp_t = cl.loc[t_names, "response"].astype(bool).to_numpy()
    rho_t = pt.loc[t_names, "rho"].to_numpy(float)
    ceil_t = np.sqrt(np.maximum(rho_t, 0.0))

    txt.append(f"\nK562 GW locked test triage ROI (T={len(t_names):,}, triaged rho_tilde>0.1: {tri.sum():,} = {100*tri.mean():.1f}%):")
    for nm, mask in [("r_linear > 0.5", r_lin > 0.5), ("r_linear > 0.3", r_lin > 0.3), ("ceiling > 0.5", ceil_t > 0.5), ("detectable_resp", resp_t)]:
        rec_tri = float(mask[tri].sum() / max(mask.sum(), 1))
        rec_sel = float(mask[sel_pool].sum() / max(mask.sum(), 1))
        txt.append(f"  {nm:<16}: total={mask.sum():4d} | in triaged ({100*tri.mean():.1f}%)={mask[tri].sum():4d} ({100*rec_tri:.1f}% recall) | in sel_pool ({100*sel_pool.mean():.1f}%)={mask[sel_pool].sum():4d} ({100*rec_sel:.1f}% recall)")

    # Save ROI CSV (add triage metrics for K562)
    df_out = pd.DataFrame(rows)
    out_dir = ROOT / "results" / "ceiling"
    df_out.to_csv(out_dir / "gw_roi_summary.csv", index=False)
    out_txt = "\n".join(txt) + "\n"
    (out_dir / "gw_roi_summary.txt").write_text(out_txt)
    print(out_txt)


if __name__ == "__main__":
    main()
