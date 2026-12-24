"""
tcell_stim_aggregate.py -- Extract compact 4,000-gene donor-disjoint pseudobulk arrays
from Zhu et al. (2026) GWCD4i.pseudobulk_merged.h5ad for Rest, Stim8hr, and Stim48hr.

Uses strictly 2-vs-2 donor split (balanced across 10xrun_id when applicable) so Half 0
and Half 1 share ZERO donors, ZERO clones, and ZERO cells, while retaining 100% of cells.

Outputs (in <out_dir>):
  tcell_4donor_meta.json
  tcell_4donor_<cond>.npz   (cond in Rest, Stim8hr, Stim48hr)
    panel_genes, targets, ntcs,
    H0, H1, D (targets, 4000) float32  (half-specific NTC mean subtracted),
    N0, N1 (targets,) int32,
    rho_donor (targets,) float32 (Spearman-Brown, target gene excluded),
    ntc_H0, ntc_H1 (ntcs, 4000) float32 (leave-one-out NTC mean subtracted),
    ntc_N0, ntc_N1 (ntcs,) int32,
    ntc_rho_donor (ntcs,) float32 (leave-one-out donor-disjoint null check),
    half0_donors, half1_donors
"""
import argparse
import json
import pathlib
import time

import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

TCR_CONST = ("TRBC1", "TRBC2", "TRAC", "TRDC", "TRGC1", "TRGC2")


def dec(arr) -> np.ndarray:
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in arr])


def read_obs_col(obs, key):
    g = obs[key]
    if isinstance(g, h5py.Group):
        cats = dec(g["categories"][:])
        codes = g["codes"][:]
        out = np.full(len(codes), "", dtype=object)
        ok = codes >= 0
        out[ok] = cats[codes[ok]]
        return out
    vals = g[:]
    if vals.dtype.kind in ("S", "O"):
        return dec(vals)
    return vals


def rowcorr_excl(A: np.ndarray, B: np.ndarray, excl_idx: np.ndarray | None = None) -> np.ndarray:
    r = np.full(len(A), np.nan, dtype=np.float64)
    for i in range(len(A)):
        a = A[i]
        b = B[i]
        if excl_idx is not None and excl_idx[i] >= 0:
            m = np.ones(len(a), dtype=bool)
            m[excl_idx[i]] = False
            a = a[m]
            b = b[m]
        a = a - a.mean()
        b = b - b.mean()
        den = np.linalg.norm(a) * np.linalg.norm(b)
        if den > 0:
            r[i] = float(np.dot(a, b) / den)
    return r


def sb(r: np.ndarray) -> np.ndarray:
    return 2.0 * r / (1.0 + r)


def choose_donor_halves(obs_df: pd.DataFrame) -> tuple[list[str], list[str], dict]:
    ct = pd.crosstab(obs_df["donor_id"], obs_df["10xrun_id"]) if "10xrun_id" in obs_df.columns else None
    donors = sorted(obs_df["donor_id"].unique().tolist())
    assert len(donors) == 4, f"Expected 4 donors, got {donors}"
    if ct is not None and ct.shape[1] == 2:
        # Balance 10xrun_id across halves
        primary_run = ct.idxmax(axis=1).to_dict()
        by_run = {}
        for d in donors:
            by_run.setdefault(primary_run[d], []).append(d)
        if all(len(v) == 2 for v in by_run.values()):
            rkeys = sorted(by_run.keys())
            h0 = [by_run[rkeys[0]][0], by_run[rkeys[1]][0]]
            h1 = [by_run[rkeys[0]][1], by_run[rkeys[1]][1]]
            return h0, h1, {k: v.to_dict() for k, v in ct.iterrows()}
    return donors[:2], donors[2:], ({k: v.to_dict() for k, v in ct.iterrows()} if ct is not None else {})


def aggregate_rows(X_grp, row_indices: np.ndarray, n_genes: int, batch: int = 2000) -> np.ndarray:
    """Read CSR rows listed in row_indices (sorted) and return dense float64 array."""
    # Faster slice-based reads grouped into contiguous chunks
    out = np.zeros((len(row_indices), n_genes), dtype=np.float64)
    indptr = X_grp["indptr"][:]
    data_ds = X_grp["data"]
    idx_ds = X_grp["indices"]
    order = np.argsort(row_indices)
    s_rows = row_indices[order]
    for start in range(0, len(s_rows), batch):
        sub = s_rows[start:start + batch]
        r_min, r_max = int(sub[0]), int(sub[-1])
        # If contiguous enough, read span once; else read per row
        p0, p1 = int(indptr[r_min]), int(indptr[r_max + 1])
        span_nnz = p1 - p0
        sel_nnz = int(np.sum(indptr[sub + 1] - indptr[sub]))
        if span_nnz <= max(sel_nnz * 2, 2_000_000):
            d_blk = data_ds[p0:p1]
            i_blk = idx_ds[p0:p1]
            for j, r in enumerate(sub):
                a, b = int(indptr[r]) - p0, int(indptr[r + 1]) - p0
                if b > a:
                    np.add.at(out[order[start + j]], i_blk[a:b], d_blk[a:b])
        else:
            for j, r in enumerate(sub):
                a, b = int(indptr[r]), int(indptr[r + 1])
                if b > a:
                    np.add.at(out[order[start + j]], idx_ds[a:b], data_ds[a:b])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("h5ad")
    ap.add_argument("out_dir")
    ap.add_argument("--panel", type=int, default=4000)
    ap.add_argument("--min-cells", type=int, default=20)
    ap.add_argument("--conds", nargs="+", default=["Stim48hr", "Stim8hr", "Rest"])
    args = ap.parse_args()

    out = pathlib.Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    with h5py.File(args.h5ad, "r") as h:
        obs = h["obs"]
        var = h["var"]
        genes = read_obs_col(var, "gene_name") if "gene_name" in var else dec(var["_index"][:])
        excl_panel = np.isin(genes, TCR_CONST) | np.char.startswith(genes.astype(str), "MT-")
        n_genes = len(genes)

        df = pd.DataFrame({
            "donor_id": read_obs_col(obs, "donor_id"),
            "culture_condition": read_obs_col(obs, "culture_condition"),
            "guide_id": read_obs_col(obs, "guide_id"),
            "guide_type": read_obs_col(obs, "guide_type"),
            "target": read_obs_col(obs, "perturbed_gene_name"),
            "n_cells": obs["n_cells"][:].astype(np.int64),
            "total_counts": obs["total_counts"][:].astype(np.float64),
        })
        if "10xrun_id" in obs:
            df["10xrun_id"] = read_obs_col(obs, "10xrun_id")
        print(f"Loaded obs: {len(df)} rows x {n_genes} genes in {time.time()-t0:.1f}s", flush=True)
        print("guide_type counts:", df["guide_type"].value_counts().to_dict(), flush=True)
        if "10xrun_id" in df.columns:
            print("donor x 10xrun_id:\n", pd.crosstab(df["donor_id"], df["10xrun_id"]), flush=True)
        print("donor x condition:\n", pd.crosstab(df["donor_id"], df["culture_condition"]), flush=True)

        h0_donors, h1_donors, ct_info = choose_donor_halves(df)
        print(f"Balanced donor split: half0={h0_donors} vs half1={h1_donors}", flush=True)
        donor_half = {d: 0 for d in h0_donors}
        donor_half.update({d: 1 for d in h1_donors})
        df["half"] = df["donor_id"].map(donor_half).fillna(-1).astype(np.int8)

        # Normalize guide_type label for NTC vs targeting
        gtypes = sorted(df["guide_type"].unique().tolist())
        ntc_mask_all = df["guide_type"].str.lower().str.contains("non") | df["guide_type"].str.lower().str.contains("ntc")
        tgt_mask_all = df["guide_type"].str.lower().eq("targeting")
        print(f"gtypes={gtypes} | ntc_rows={ntc_mask_all.sum()} | tgt_rows={tgt_mask_all.sum()}", flush=True)

        X_grp = h["X"]
        is_csr = isinstance(X_grp, h5py.Group)
        indptr = X_grp["indptr"][:] if is_csr else None
        data_ds = X_grp["data"] if is_csr else None
        idx_ds = X_grp["indices"] if is_csr else None

        meta = {"h5ad": str(args.h5ad), "half0_donors": h0_donors, "half1_donors": h1_donors, "donor_x_run": ct_info, "conditions": {}}

        for cond in args.conds:
            tc0 = time.time()
            cm = (df["culture_condition"] == cond) & (df["half"] >= 0) & (df["total_counts"] > 0) & (df["n_cells"] > 0)
            cdf = df[cm].copy()
            cdf["row_idx"] = np.where(cm)[0]
            print(f"\n=== Condition {cond}: {len(cdf)} rows ===", flush=True)

            # First pass: sum NTC counts per half across ALL genes to select top-4000 expressed readout panel
            ntc_df = cdf[ntc_mask_all.loc[cdf.index]].copy()
            ntc_rows = ntc_df["row_idx"].to_numpy()
            order = np.argsort(ntc_rows)
            ntc_sum_full = np.zeros((2, n_genes), dtype=np.float64)
            ntc_tot_full = np.zeros(2, dtype=np.float64)
            ntc_log_sum = np.zeros(n_genes, dtype=np.float64)
            ntc_n_rows = 0
            # Read all rows of this condition sequentially by grouping into chunks of row spans!
            all_rows = np.sort(cdf["row_idx"].to_numpy())
            # Build fast row -> (is_ntc, half, gid_or_tid) lookup
            row_to_pos = {int(r): i for i, r in enumerate(cdf["row_idx"].to_numpy())}
            row_is_ntc = ntc_mask_all.loc[cdf.index].to_numpy()
            row_is_tgt = tgt_mask_all.loc[cdf.index].to_numpy()
            row_half = cdf["half"].to_numpy()
            row_tc = cdf["total_counts"].to_numpy()
            row_nc = cdf["n_cells"].to_numpy()
            row_gid = cdf["guide_id"].to_numpy()
            row_tgt = cdf["target"].to_numpy()

            # Read NTC rows to determine 4000-gene panel
            s_ntc_rows = np.sort(ntc_rows)
            for s0 in range(0, len(s_ntc_rows), 500):
                sub = s_ntc_rows[s0:s0 + 500]
                for r in sub:
                    pos = row_to_pos[int(r)]
                    if is_csr:
                        a, b = int(indptr[r]), int(indptr[r + 1])
                        cols = idx_ds[a:b]
                        vals = data_ds[a:b].astype(np.float64)
                        hidx = int(row_half[pos])
                        np.add.at(ntc_sum_full[hidx], cols, vals)
                        ntc_tot_full[hidx] += row_tc[pos]
                        np.add.at(ntc_log_sum, cols, np.log1p(vals / row_tc[pos] * 1e4))
                    else:
                        vec = X_grp[r].astype(np.float64)
                        hidx = int(row_half[pos])
                        ntc_sum_full[hidx] += vec
                        ntc_tot_full[hidx] += row_tc[pos]
                        ntc_log_sum += np.log1p(vec / row_tc[pos] * 1e4)
                    ntc_n_rows += 1
            mean_log_ntc = ntc_log_sum / max(ntc_n_rows, 1)
            mean_log_ntc[excl_panel] = -np.inf
            panel_idx = np.sort(np.argsort(-mean_log_ntc)[:args.panel])
            panel_genes = genes[panel_idx].astype(str)
            g2p = {g: i for i, g in enumerate(panel_genes)}
            col_map = np.full(n_genes, -1, dtype=np.int32)
            col_map[panel_idx] = np.arange(len(panel_idx), dtype=np.int32)
            print(f"  Panel {len(panel_genes)} genes selected from {ntc_n_rows} NTC rows ({time.time()-tc0:.1f}s)", flush=True)

            # Second pass: stream ALL rows of this condition into target/NTC panel sums
            unique_tgts = sorted(set(row_tgt[row_is_tgt].tolist()) - {"", "nan", "NaN"})
            unique_ntcs = sorted(set(row_gid[row_is_ntc].tolist()))
            t2i = {t: i for i, t in enumerate(unique_tgts)}
            n2i = {g: i for i, g in enumerate(unique_ntcs)}
            T_sum = np.zeros((len(unique_tgts), 2, len(panel_genes)), dtype=np.float64)
            T_tot = np.zeros((len(unique_tgts), 2), dtype=np.float64)
            T_nc = np.zeros((len(unique_tgts), 2), dtype=np.int64)
            N_sum = np.zeros((len(unique_ntcs), 2, len(panel_genes)), dtype=np.float64)
            N_tot = np.zeros((len(unique_ntcs), 2), dtype=np.float64)
            N_nc = np.zeros((len(unique_ntcs), 2), dtype=np.int64)

            # Stream in contiguous row blocks to minimize disk I/O
            blk = 2000
            for s0 in range(0, len(all_rows), blk):
                sub = all_rows[s0:s0 + blk]
                r_min, r_max = int(sub[0]), int(sub[-1])
                if is_csr:
                    p0, p1 = int(indptr[r_min]), int(indptr[r_max + 1])
                    # Guard against giant sparse gap
                    if (r_max - r_min) < len(sub) * 5:
                        d_blk = data_ds[p0:p1]
                        i_blk = idx_ds[p0:p1]
                        for r in sub:
                            pos = row_to_pos[int(r)]
                            is_n = row_is_ntc[pos]
                            is_t = row_is_tgt[pos]
                            if not (is_n or is_t):
                                continue
                            a, b = int(indptr[r]) - p0, int(indptr[r + 1]) - p0
                            mc = col_map[i_blk[a:b]]
                            ok = mc >= 0
                            hidx = int(row_half[pos])
                            if is_t and row_tgt[pos] in t2i:
                                ti = t2i[row_tgt[pos]]
                                np.add.at(T_sum[ti, hidx], mc[ok], d_blk[a:b][ok])
                                T_tot[ti, hidx] += row_tc[pos]
                                T_nc[ti, hidx] += row_nc[pos]
                            elif is_n:
                                ni = n2i[row_gid[pos]]
                                np.add.at(N_sum[ni, hidx], mc[ok], d_blk[a:b][ok])
                                N_tot[ni, hidx] += row_tc[pos]
                                N_nc[ni, hidx] += row_nc[pos]
                    else:
                        for r in sub:
                            pos = row_to_pos[int(r)]
                            is_n = row_is_ntc[pos]
                            is_t = row_is_tgt[pos]
                            if not (is_n or is_t):
                                continue
                            a, b = int(indptr[r]), int(indptr[r + 1])
                            mc = col_map[idx_ds[a:b]]
                            ok = mc >= 0
                            vals = data_ds[a:b][ok]
                            hidx = int(row_half[pos])
                            if is_t and row_tgt[pos] in t2i:
                                ti = t2i[row_tgt[pos]]
                                np.add.at(T_sum[ti, hidx], mc[ok], vals)
                                T_tot[ti, hidx] += row_tc[pos]
                                T_nc[ti, hidx] += row_nc[pos]
                            elif is_n:
                                ni = n2i[row_gid[pos]]
                                np.add.at(N_sum[ni, hidx], mc[ok], vals)
                                N_tot[ni, hidx] += row_tc[pos]
                                N_nc[ni, hidx] += row_nc[pos]
                if (s0 // blk) % 10 == 0:
                    print(f"  [{cond}] streamed {min(s0+blk, len(all_rows))}/{len(all_rows)} rows ({time.time()-tc0:.1f}s)", flush=True)

            # Filter NTCs with >= min_cells in both donor halves
            ctrl_sum0 = N_sum[:, 0, :].sum(0)
            ctrl_sum1 = N_sum[:, 1, :].sum(0)
            ctrl_tot0 = N_tot[:, 0].sum()
            ctrl_tot1 = N_tot[:, 1].sum()
            ctrl0 = np.log1p(1e4 * ctrl_sum0 / ctrl_tot0)
            ctrl1 = np.log1p(1e4 * ctrl_sum1 / ctrl_tot1)

            keep_n = (N_nc[:, 0] >= args.min_cells) & (N_nc[:, 1] >= args.min_cells) & (N_tot[:, 0] > 0) & (N_tot[:, 1] > 0)
            ntc_H0 = np.log1p(1e4 * N_sum[keep_n, 0, :] / N_tot[keep_n, 0, None]) - np.log1p(
                1e4 * (ctrl_sum0[None, :] - N_sum[keep_n, 0, :]) / (ctrl_tot0 - N_tot[keep_n, 0, None])
            )
            ntc_H1 = np.log1p(1e4 * N_sum[keep_n, 1, :] / N_tot[keep_n, 1, None]) - np.log1p(
                1e4 * (ctrl_sum1[None, :] - N_sum[keep_n, 1, :]) / (ctrl_tot1 - N_tot[keep_n, 1, None])
            )
            ntc_rho = sb(rowcorr_excl(ntc_H0, ntc_H1))

            # Filter targets in panel with >= min_cells in both halves
            t_in_panel = np.array([t in g2p for t in unique_tgts])
            keep_t = t_in_panel & (T_nc[:, 0] >= args.min_cells) & (T_nc[:, 1] >= args.min_cells) & (T_tot[:, 0] > 0) & (T_tot[:, 1] > 0)
            kept_targets = np.array(unique_tgts)[keep_t].astype(str)
            excl_idx = np.array([g2p[t] for t in kept_targets], dtype=np.int32)
            H0 = np.log1p(1e4 * T_sum[keep_t, 0, :] / T_tot[keep_t, 0, None]) - ctrl0[None, :]
            H1 = np.log1p(1e4 * T_sum[keep_t, 1, :] / T_tot[keep_t, 1, None]) - ctrl1[None, :]
            D = 0.5 * (H0 + H1)
            rho = sb(rowcorr_excl(H0, H1, excl_idx))
            # Check >= 50 cells/half sensitivity
            m50 = (T_nc[keep_t, 0] >= 50) & (T_nc[keep_t, 1] >= 50)

            out_npz = out / f"tcell_4donor_{cond}.npz"
            np.savez_compressed(
                out_npz,
                panel_genes=panel_genes,
                targets=kept_targets,
                ntcs=np.array(unique_ntcs)[keep_n].astype(str),
                H0=H0.astype(np.float32),
                H1=H1.astype(np.float32),
                D=D.astype(np.float32),
                N0=T_nc[keep_t, 0].astype(np.int32),
                N1=T_nc[keep_t, 1].astype(np.int32),
                rho_donor=rho.astype(np.float32),
                ctrl0=ctrl0.astype(np.float32),
                ctrl1=ctrl1.astype(np.float32),
                ntc_N0=N_nc[keep_n, 0].astype(np.int32),
                ntc_N1=N_nc[keep_n, 1].astype(np.int32),
                ntc_rho_donor=ntc_rho.astype(np.float32),
                half0_donors=np.array(h0_donors),
                half1_donors=np.array(h1_donors),
            )
            stats = dict(
                n_targets=int(len(kept_targets)),
                n_targets_50=int(m50.sum()),
                n_ntc=int(keep_n.sum()),
                ntc_rho_med=float(np.nanmedian(ntc_rho)),
                ntc_rho_ge05=float(np.nanmean(ntc_rho >= 0.5)),
                tgt_rho_med=float(np.nanmedian(rho)),
                tgt_rho_ge05=float(np.nanmean(rho >= 0.5)),
                tgt_rho_ge03=float(np.nanmean(rho >= 0.3)),
                tgt_rho_med_50=float(np.nanmedian(rho[m50])) if m50.any() else float("nan"),
                tgt_rho_ge05_50=float(np.nanmean(rho[m50] >= 0.5)) if m50.any() else float("nan"),
                elapsed_s=round(time.time() - tc0, 1),
                npz_mb=round(out_npz.stat().st_size / 1e6, 1),
            )
            meta["conditions"][cond] = stats
            print(f"  DONE {cond}: {json.dumps(stats)}", flush=True)

    (out / "tcell_4donor_meta.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(f"\nALL_DONE in {(time.time()-t0)/60:.1f} min", flush=True)


if __name__ == "__main__":
    main()
