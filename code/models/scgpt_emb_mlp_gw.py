"""
scgpt_emb_mlp_gw.py -- Module A3 (Part 2):
Foundation-model gene embedding (scGPT whole-human encoder weights) + Nonlinear Residual MLP
(and Ridge baseline) on FULL K562 genome-wide (7,684 targets, exact locked split AND 5-fold CV).
Extracts 16-pass MC-Dropout variance as model uncertainty, plus NN distance & prediction norm.
Evaluates ceiling, confidence diagnostics, NCP-nocell, Mond-prior, and Mond-select like-for-like against linear.
"""
import json
import pathlib
import sys
import time
import warnings

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
from scipy.stats import spearmanr
from sklearn.linear_model import Ridge

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "analysis"))
import c3_bounds as c3  # noqa: E402
import c3_data as cd  # noqa: E402
import c3_select as cs  # noqa: E402
import k562_phase3_minimal as p3  # noqa: E402
import prospective as pr  # noqa: E402

warnings.filterwarnings("ignore")
ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "scgpt_gw_mlp"
CKPT = pathlib.Path.home() / "route1_scgpt" / "ckpt" / "best_model.pt"
VOCAB = pathlib.Path.home() / "route1_scgpt" / "ckpt" / "vocab.json"
SEED = 20261206


def load_scgpt_embeddings(targets, D_train=None, gi_train=None):
    """Extract 512-dim pretrained gene token embeddings from scGPT checkpoint."""
    vocab = json.loads(VOCAB.read_text())
    sd = torch.load(CKPT, map_location="cpu", weights_only=False)
    emb_key = next(k for k in sd if "encoder.embedding.weight" in k)
    W = sd[emb_key].float().numpy()  # (V, 512)
    dim = W.shape[1]
    X = np.zeros((len(targets), dim), dtype=np.float32)
    mapped = np.zeros(len(targets), dtype=bool)
    for i, t in enumerate(targets):
        if t in vocab and vocab[t] < W.shape[0]:
            X[i] = W[vocab[t]]
            mapped[i] = True
    # Fill unmapped with mean mapped embedding (zero-leakage)
    if (~mapped).any():
        X[~mapped] = X[mapped].mean(0)
    # Standardize using full pretrained table stats (independent of target responses)
    mu = X.mean(0, keepdims=True)
    sd_ = X.std(0, keepdims=True) + 1e-6
    X = (X - mu) / sd_
    return X, float(mapped.mean()), int(mapped.sum())


class ResMLP(nn.Module):
    def __init__(self, d_in, d_hidden, d_out, dropout=0.25):
        super().__init__()
        self.inp = nn.Sequential(nn.Linear(d_in, d_hidden), nn.LayerNorm(d_hidden), nn.GELU(), nn.Dropout(dropout))
        self.blk = nn.Sequential(nn.Linear(d_hidden, d_hidden), nn.LayerNorm(d_hidden), nn.GELU(), nn.Dropout(dropout),
                                 nn.Linear(d_hidden, d_hidden), nn.LayerNorm(d_hidden))
        self.act = nn.GELU()
        self.drop = nn.Dropout(dropout)
        self.out = nn.Linear(d_hidden, d_out)

    def forward(self, x):
        h = self.inp(x)
        h = self.act(h + self.blk(h))
        return self.out(self.drop(h))


def train_predict_mlp(X_tr, Y_tr, X_te, dev, seed=0, epochs=40, bs=128, mc_passes=16):
    torch.manual_seed(seed)
    np.random.seed(seed)
    rng = np.random.default_rng(seed)
    n_tr = len(X_tr)
    perm = rng.permutation(n_tr)
    n_val = max(64, int(0.12 * n_tr))
    iv, it = perm[:n_val], perm[n_val:]

    # Center targets on training split mean
    y_mean = Y_tr[it].mean(0, keepdims=True)
    Ytr_t = torch.tensor(Y_tr[it] - y_mean, dtype=torch.float32, device=dev)
    Xtr_t = torch.tensor(X_tr[it], dtype=torch.float32, device=dev)
    Xva_t = torch.tensor(X_tr[iv], dtype=torch.float32, device=dev)
    Yva_t = torch.tensor(Y_tr[iv] - y_mean, dtype=torch.float32, device=dev)
    Xte_t = torch.tensor(X_te, dtype=torch.float32, device=dev)

    model = ResMLP(X_tr.shape[1], 256, Y_tr.shape[1], dropout=0.25).to(dev)
    opt = torch.optim.AdamW(model.parameters(), lr=1e-3, weight_decay=2e-2)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs)
    best_loss, best_state, patience = float("inf"), None, 0

    for ep in range(epochs):
        model.train()
        order = torch.randperm(len(it), device=dev)
        for s in range(0, len(it), bs):
            idx = order[s:s + bs]
            opt.zero_grad()
            loss = ((model(Xtr_t[idx]) - Ytr_t[idx]) ** 2).mean()
            loss.backward()
            opt.step()
        sched.step()
        model.eval()
        with torch.no_grad():
            vl = float(((model(Xva_t) - Yva_t) ** 2).mean().item())
        if vl < best_loss:
            best_loss = vl
            best_state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}
            patience = 0
        else:
            patience += 1
            if patience >= 8:
                break

    model.load_state_dict({k: v.to(dev) for k, v in best_state.items()})
    model.eval()
    with torch.no_grad():
        pred = model(Xte_t).cpu().numpy() + y_mean
    # 16-pass MC Dropout uncertainty (higher confidence = -mean_var)
    model.train()
    preds_mc = []
    with torch.no_grad():
        for _ in range(mc_passes):
            preds_mc.append(model(Xte_t).cpu().numpy())
    mc_var = np.stack(preds_mc, axis=0).var(axis=0).mean(axis=1)
    return pred.astype(np.float32), mc_var.astype(np.float32)


def model_side_scores(pred_te, Y_tr, b_tr):
    """NN cosine distance (negated) & prediction norm (deviation from mean)."""
    dev_tr = Y_tr - b_tr
    dev_te = pred_te - b_tr
    pred_norm = np.linalg.norm(dev_te, axis=1)
    A = dev_te / np.maximum(np.linalg.norm(dev_te, axis=1, keepdims=True), 1e-12)
    B = dev_tr / np.maximum(np.linalg.norm(dev_tr, axis=1, keepdims=True), 1e-12)
    nn_sim = (A @ B.T).max(axis=1)
    return nn_sim, pred_norm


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


def main():
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    dev = torch.device("mps" if torch.backends.mps.is_available() else ("cuda" if torch.cuda.is_available() else "cpu"))
    print(f"Device: {dev} | loading k562_gwps...", flush=True)
    d = cd.load("k562_gwps")
    targets = d.df.target.astype(str).tolist()
    X, frac_map, n_map = load_scgpt_embeddings(targets)
    print(f"scGPT embeddings: {n_map}/{len(targets)} ({frac_map:.3f}) mapped, dim={X.shape[1]}", flush=True)
    n = len(targets)
    rho = d.df.rho.to_numpy(float)

    # 1. 5-fold CV over ALL 7,684 targets (like-for-like against linear model!)
    rng = np.random.default_rng(20261123)
    folds = np.array_split(rng.permutation(n), 5)
    pred_mlp = np.zeros((n, d.D.shape[1]), dtype=np.float32)
    var_mlp = np.zeros(n, dtype=np.float32)
    nn_mlp = np.zeros(n, dtype=np.float32)
    norm_mlp = np.zeros(n, dtype=np.float32)
    pred_ridge = np.zeros((n, d.D.shape[1]), dtype=np.float32)
    for fi, te in enumerate(folds):
        tr = np.setdiff1d(np.arange(n), te)
        b_tr = d.D[tr].mean(0)
        pm, vm = train_predict_mlp(X[tr], d.D[tr], X[te], dev, seed=100 + fi)
        pred_mlp[te], var_mlp[te] = pm, vm
        nn_mlp[te], norm_mlp[te] = model_side_scores(pm, d.D[tr], b_tr)
        # Ridge baseline on same scGPT embeddings
        rg = Ridge(alpha=100.0).fit(X[tr], d.D[tr] - b_tr)
        pred_ridge[te] = (rg.predict(X[te]) + b_tr).astype(np.float32)
        print(f"  5-fold {fi}: MLP med r={np.median(p3.rowcorr(pm, d.D[te], d.mask[te])):.3f}, "
              f"Ridge med r={np.median(p3.rowcorr(pred_ridge[te], d.D[te], d.mask[te])):.3f}", flush=True)

    r_mlp = p3.rowcorr(pred_mlp.astype(float), d.D, d.mask)
    r_ridge = p3.rowcorr(pred_ridge.astype(float), d.D, d.mask)
    conf_mc = -var_mlp  # higher = more confident
    ceil = np.sqrt(np.clip(rho, 0, 1))
    pd.DataFrame({
        "target": targets, "rho": rho, "ceiling": ceil,
        "r_mlp": r_mlp, "r_ridge": r_ridge, "mc_var": var_mlp,
        "nn_sim": nn_mlp, "pred_norm": norm_mlp,
    }).to_csv(OUT / "per_target_5fold.csv", index=False)

    # 2. Exact locked split evaluation (P=3074, B=1921, T=2689)
    P, B, T = pr.split(n)
    BT = np.r_[B, T]
    # Train MLP on P, predict BT; 5-fold CF on P for conformal training
    b_P = d.D[P].mean(0)
    pm_bt, vm_bt = train_predict_mlp(X[P], d.D[P], X[BT], dev, seed=SEED)
    nn_bt, nm_bt = model_side_scores(pm_bt, d.D[P], b_P)
    e_all = np.zeros(n)
    mc_all = np.zeros(n)
    nn_all = np.zeros(n)
    nm_all = np.zeros(n)
    e_all[BT] = 1.0 - p3.rowcorr(pm_bt.astype(float), d.D[BT], d.mask[BT])
    mc_all[BT], nn_all[BT], nm_all[BT] = -vm_bt, nn_bt, nm_bt
    for fi, pf in enumerate(np.array_split(np.random.default_rng(SEED).permutation(P), 5)):
        tr = np.setdiff1d(P, pf)
        bp = d.D[tr].mean(0)
        pp, vp = train_predict_mlp(X[tr], d.D[tr], X[pf], dev, seed=200 + fi)
        nnp, nmp = model_side_scores(pp, d.D[tr], bp)
        e_all[pf] = 1.0 - p3.rowcorr(pp.astype(float), d.D[pf], d.mask[pf])
        mc_all[pf], nn_all[pf], nm_all[pf] = -vp, nnp, nmp

    F = {c: d.df[c].to_numpy(dtype=float) for c in ["rho", "log_cells", "basal", "go_n", "log_eff", *d.xcols]}
    F.update({"e": e_all, "mc": mc_all, "nn": nn_all, "norm": nm_all})
    # Compute GO & embedding neighbour priors strictly from P (zero leakage)
    q = np.r_[P, BT]
    S_go = d.J[np.ix_(q, P)].copy()
    S_go[np.arange(len(P)), np.arange(len(P))] = -np.inf
    for k, v in [("go_rho", F["rho"]), ("go_eff", F["log_eff"])]:
        F[k] = np.full(n, np.nan)
        F[k][q] = cd.knn_mean(S_go, v[P])
    # Embedding neighbour reliability in scGPT embedding space
    Xn = X / np.maximum(np.linalg.norm(X, axis=1, keepdims=True), 1e-12)
    S_emb = Xn[q] @ Xn[P].T
    S_emb[np.arange(len(P)), np.arange(len(P))] = -np.inf
    F["emb_rho"] = np.full(n, np.nan)
    F["emb_rho"][q] = cd.knn_mean(S_emb, F["rho"][P])
    mcols = ["mc", "nn", "norm"]
    _, nocell = c3.xline_f(d.xcols)
    Xmat = lambda cols: np.column_stack([F[c] for c in cols])  # noqa: E731
    F["rho_t_nocell"] = c3.crossfit_on_P(Xmat(nocell), F["rho"], P, BT)
    st = c3.prior_strata(F, d.xcols)
    s_mod = np.exp(c3.crossfit_on_P(Xmat(mcols), np.log(np.maximum(e_all, 0) + 1e-6), P, BT))
    s_nc = np.exp(c3.crossfit_on_P(Xmat(["rho_t_nocell"] + mcols + nocell), np.log(np.maximum(e_all, 0) + 1e-6), P, BT))

    ups = {
        "SCP": np.full(len(T), c3.scp_q(e_all[B])),
        "NCP-model": s_mod[T] * c3.scp_q(e_all[B] / s_mod[B]),
        "NCP-nocell": s_nc[T] * c3.scp_q(e_all[B] / s_nc[B]),
        "Mond-prior": s_nc[T] * c3.strat_q(e_all[B] / s_nc[B], st[B], st[T]),
        "Rob2-prior": s_nc[T] * c3.strat_q(e_all[B] / s_nc[B], st[B], st[T], lambda x: c3.robust_q(x, 2)),
    }
    eT, rhoT, stT = e_all[T], rho[T], st[T]
    tb = np.digitize(rhoT, np.quantile(rhoT, [1 / 3, 2 / 3]))
    tri = F["rho_t_nocell"][T] > pr.TRIAGE
    tri_B = F["rho_t_nocell"][B] > pr.TRIAGE
    s_tri = s_nc[B][tri_B]
    ups_tri = {
        "SCP": np.full(tri.sum(), c3.scp_q(e_all[B][tri_B])),
        "NCP-nocell": s_nc[T][tri] * c3.scp_q(e_all[B][tri_B] / s_tri),
        "Mond-prior": s_nc[T][tri] * c3.strat_q(e_all[B][tri_B] / s_tri, st[B][tri_B], stT[tri]),
    }

    r_all = 1.0 - e_all
    thr = float(np.median(r_all[P]))
    good = r_all[T] > thr
    null_B = r_all[B] <= thr
    mu_mod = c3.crossfit_on_P(Xmat(mcols), r_all, P, BT)
    mu_nc = c3.crossfit_on_P(Xmat(mcols + nocell), r_all, P, BT)
    sel_res = {}
    for sname, sel in [
        ("model_pool", cs.bh(cs.conformal_p(mu_mod[B], null_B, mu_mod[T]), cs.Q)),
        ("nocell_pool", cs.bh(cs.conformal_p(mu_nc[B], null_B, mu_nc[T]), cs.Q)),
        ("nocell_mond", strat_bh_select(mu_nc[B], null_B, st[B], mu_nc[T], stT, cs.Q)),
    ]:
        sel_res[sname] = dict(
            fdp=float((~good[sel]).mean()) if sel.any() else 0.0,
            power=float((sel & good).sum() / max(good.sum(), 1)),
            fdp_comp=float((~good[sel & stT]).mean()) if (sel & stT).any() else np.nan,
            fdp_incomp=float((~good[sel & ~stT]).mean()) if (sel & ~stT).any() else np.nan,
            n_sel=int(sel.sum()),
        )

    lines = [
        f"scGPT-embedding Residual MLP on FULL K562 GW (n={n}, mapped={n_map}/{n}={frac_map:.3f}, time={(time.time()-t0)/60:.1f} min)",
        f"\n### 5-fold CV (all 7,684 targets)",
        f"  MLP   median r={np.median(r_mlp):.3f}, r>0.5={(r_mlp>0.5).mean():.3f}, r>ceil+0.05={(r_mlp>ceil+0.05).mean():.3f}, "
        f"Spearman(r,rho)={spearmanr(r_mlp, rho)[0]:.3f}, Spearman(MC_conf,r)={spearmanr(conf_mc, r_mlp)[0]:.3f}, "
        f"Spearman(NN,r)={spearmanr(nn_mlp, r_mlp)[0]:.3f}",
        f"  Ridge median r={np.median(r_ridge):.3f}, r>0.5={(r_ridge>0.5).mean():.3f}, r>ceil+0.05={(r_ridge>ceil+0.05).mean():.3f}, "
        f"Spearman(r,rho)={spearmanr(r_ridge, rho)[0]:.3f}",
        f"\n### Locked split (P={len(P)}, B={len(B)}, T={len(T)}, comp={stT.sum()}, triaged={tri.sum()})",
        f"  Spearman(rho_tilde, rho)={spearmanr(F['rho_t_nocell'][T], rhoT)[0]:.3f}",
        f"  ALL TARGETS:",
    ]
    for m, u in ups.items():
        cov = eT <= u
        lines.append(f"    {m:<12} marg={cov.mean():.3f} low1/3={cov[tb==0].mean():.3f} comp={cov[stT].mean():.3f} "
                     f"incomp={cov[~stT].mean():.3f} info<0.8={(u<0.8).mean():.3f} AUGRC={p3.augrc(-u, eT):.3f}")
    tb_tri = np.digitize(rhoT[tri], np.quantile(rhoT[tri], [1 / 3, 2 / 3]))
    lines.append(f"  TRIAGED (rho_tilde>0.1, n={tri.sum()}):")
    for m, u in ups_tri.items():
        cov = eT[tri] <= u
        lines.append(f"    {m:<12} marg={cov.mean():.3f} low1/3={cov[tb_tri==0].mean():.3f} comp={cov[stT[tri]].mean():.3f} "
                     f"incomp={cov[~stT[tri]].mean():.3f} info<0.8={(u<0.8).mean():.3f}")
    lines.append(f"  SELECTION (r > {thr:.3f}, q=0.20):")
    for sn, sv in sel_res.items():
        lines.append(f"    {sn:<12} FDP={sv['fdp']:.3f} pow={sv['power']:.3f} n={sv['n_sel']} "
                     f"| comp_FDP={sv['fdp_comp']:.3f} incomp_FDP={sv['fdp_incomp']:.3f}")

    txt = "\n".join(lines) + "\n"
    (OUT / "summary.txt").write_text(txt)
    print(txt, flush=True)


if __name__ == "__main__":
    main()
