"""
prospective.py —— 伪前瞻检验（预注册方案：plan/prospective_protocol.md）。

场景：实验室先测一部分扰动（试点 = 训练池 P + 校准集 B），再用模型预测其余扰动（T）并决定哪些预测可信。
分析代码、划分、阈值与终点在打开新筛选（Replogle 2022 K562 全基因组）之前冻结并公开哈希。
  freeze    读数据后立即把 T 的全部测量（delta、两半、实测信度、效应）置为 NaN，再计算并保存
            T 的误差上界、预测信度 ρ̃、选择结果与预测响应；输出文件的 SHA-256 写入清单（先公开清单，再揭盲）
  unblind   核对冻结文件哈希，用冻结的预测与 T 的实测计算预注册终点（逐条判定达到 / 未达到）
  leaktest  在已有数据上比较"遮盖 T"与"不遮盖 T"两种运行的冻结输出，二者必须完全相同（证明冻结结果不依赖 T 的测量）
运行：python -I -B code/analysis/prospective.py freeze|unblind|leaktest [数据集，默认 k562_gwps]
输出：results/prospective/frozen_<ds>.npz、frozen_<ds>.sha256、unblind_<ds>.txt
"""
import dataclasses
import hashlib
import pathlib
import sys
import warnings

import numpy as np
from scipy.stats import spearmanr

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import c3_bounds as c3  # noqa: E402
import c3_data as cd  # noqa: E402
import c3_select as cs  # noqa: E402
import k562_phase3_minimal as p3  # noqa: E402

warnings.filterwarnings("ignore")
ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "prospective"
# ---- 预注册参数（改动任何一项都必须在揭盲前更新方案与哈希）----
SEED = 20261206
FRAC_P, FRAC_B = 0.40, 0.25          # 其余 35% 为 T
TRIAGE = 0.1                          # 分诊阈值：ρ̃_nocell > 0.1
INFO = 0.8                            # 有信息：上界 < 0.8（保证 r > 0.2）
METHODS = ["SCP", "NCP-model", "NCP-nocell", "Rob2-nocell", "Rob3-nocell", "CQR-nocell", "Mondrian-nocell", "WCP-nocell"]
N_BOOT = 2000


def split(n: int):
    idx = np.random.default_rng(SEED).permutation(n)
    nP, nB = int(round(FRAC_P * n)), int(round(FRAC_B * n))
    return np.sort(idx[:nP]), np.sort(idx[nP:nP + nB]), np.sort(idx[nP + nB:])


def blind(d: cd.Data, T: np.ndarray) -> cd.Data:
    """T 的所有测量置为 NaN（细胞数、基线表达、先验等测量前量保留）。"""
    D, H0, H1 = d.D.copy(), d.H0.copy(), d.H1.copy()
    D[T] = H0[T] = H1[T] = np.nan
    df = d.df.copy()
    df.loc[T, ["rho", "rho_half", "delta_norm", "log_eff"]] = np.nan
    return dataclasses.replace(d, D=D, H0=H0, H1=H1, df=df)


def freeze_core(d: cd.Data, P, B, T) -> dict:
    """只用 P、B 的测量与测量前特征，给出 T 的全部冻结输出。"""
    gi = d.df.gene_idx.to_numpy()
    G, W, b = p3.fit_linear(d.D[P], gi[P], d.baseline)
    BT = np.r_[B, T]
    pred = (G @ W @ G[gi[BT]].T).T + b
    mf = cd.model_features(d, P, BT, "linear", SEED)
    e_B = 1 - p3.rowcorr(pred[:len(B)], d.D[B], d.mask[B])
    assert np.allclose(e_B, mf.e.to_numpy(float)[B]), "冻结预测与模型特征的误差不一致"
    F0 = {c: d.df[c].to_numpy(dtype=float) for c in ["rho", "log_cells", "basal", "go_n", "log_eff", *d.xcols]}
    F0.update({c: mf[c].to_numpy(dtype=float) for c in mf.columns})
    rng = np.random.default_rng(SEED + 1)
    F = dict(F0)
    ups, _ = c3.bounds(F, P, B, T, rng.permutation(len(T)), d.xcols)
    rt = F["rho_t_nocell"]
    out = dict(P=P, B=B, T=T, targets=d.df.target.to_numpy()[T].astype(str), pred=pred[len(B):].astype(np.float32),
               rho_t=rt[T], **{f"up_all|{k}": ups[k] for k in METHODS})
    _, nocell = c3.xline_f(d.xcols)
    r = 1 - F0["e"]
    thr_r = float(np.median(r[P]))
    out["thr_r"] = np.array(thr_r)

    def select(Bx, Tx):
        res = {}
        for name, cols in {"model": c3.MODEL_F, "nocell": c3.MODEL_F + nocell}.items():
            mu = c3.crossfit_on_P(np.column_stack([F0[c] for c in cols]), r, P, np.r_[Bx, Tx])
            res[name] = cs.bh(cs.conformal_p(mu[Bx], r[Bx] <= thr_r, mu[Tx]), cs.Q)
        return res

    for k, v in select(B, T).items():
        out[f"sel_all|{k}"] = v
    keep_B, keep_T = rt[B] > TRIAGE, rt[T] > TRIAGE
    Bs, Ts = B[keep_B], T[keep_T]
    out["triage"] = keep_T
    ups_s, _ = c3.bounds(dict(F0), P, Bs, Ts, rng.permutation(len(Ts)), d.xcols)
    for k in METHODS:
        out[f"up_tri|{k}"] = ups_s[k]
    for k, v in select(Bs, Ts).items():
        out[f"sel_tri|{k}"] = v
    return out


def sha256(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def freeze(ds: str):
    OUT.mkdir(parents=True, exist_ok=True)
    full = cd.load(ds)
    P, B, T = split(len(full.df))
    d = blind(full, T)
    del full
    out = freeze_core(d, P, B, T)
    path = OUT / f"frozen_{ds}.npz"
    np.savez_compressed(path, **out)
    digest = sha256(path)
    (OUT / f"frozen_{ds}.sha256").write_text(f"{digest}  {path.name}\n")
    print(f"{ds}：{len(d.df)} 个靶基因；P {len(P)}、B {len(B)}、T {len(T)}；分诊后 T {int(out['triage'].sum())}")
    print(f"冻结文件 {path}\nSHA-256 {digest}\n下一步：公开该哈希后再运行 unblind")


def leaktest(ds: str = "k562"):
    full = cd.load(ds)
    P, B, T = split(len(full.df))
    a, b = freeze_core(full, P, B, T), freeze_core(blind(full, T), P, B, T)
    bad = [k for k in a if not np.array_equal(np.asarray(a[k]), np.asarray(b[k]), equal_nan=a[k].dtype.kind == "f")]
    print(f"leaktest {ds}：{len(a)} 个冻结输出，P {len(P)}、B {len(B)}、T {len(T)}；不一致：{bad or '无'}")
    assert not bad, f"冻结输出依赖 T 的测量：{bad}"


def metrics(u, e, rho, idx_boot):
    """覆盖（边际、按 T 内实测 ρ̂ 三档）、有信息比例、上界中位、AUGRC；括号内为对 T 扰动 bootstrap 的 95% 区间。"""
    edges = np.quantile(rho, [1 / 3, 2 / 3])
    tb = np.digitize(rho, edges)

    def stat(ix):
        cov = e[ix] <= u[ix]
        return np.array([cov.mean(), *[cov[tb[ix] == k].mean() for k in range(3)], np.mean(u[ix] < INFO)])

    point = stat(np.arange(len(e)))
    boot = np.array([stat(ix) for ix in idx_boot])
    lo, hi = np.nanpercentile(boot, [2.5, 97.5], axis=0)
    return point, lo, hi, float(np.median(u[np.isfinite(u)])), p3.augrc(-u, e)


def unblind(ds: str):
    path = OUT / f"frozen_{ds}.npz"
    want = (OUT / f"frozen_{ds}.sha256").read_text().split()[0]
    assert sha256(path) == want, "冻结文件哈希不符"
    z = np.load(path, allow_pickle=False)
    d = cd.load(ds)
    P, B, T = split(len(d.df))
    assert np.array_equal(T, z["T"]) and list(d.df.target.to_numpy()[T]) == list(z["targets"])
    e = 1 - p3.rowcorr(z["pred"].astype(float), d.D[T], d.mask[T])
    rho, rt, thr_r = d.df.rho.to_numpy()[T], z["rho_t"], float(z["thr_r"])
    tri = z["triage"]
    rng = np.random.default_rng(SEED + 2)
    lines = [f"{ds} 揭盲：P {len(P)}、B {len(B)}、T {len(T)}（分诊后 {tri.sum()}）；冻结文件 SHA-256 {want}",
             f"T 实测 ρ̂ 中位 {np.median(rho):.3f}；分诊子集 {np.median(rho[tri]):.3f}；"
             f"Spearman(ρ̃, ρ̂) = {spearmanr(rt, rho)[0]:.3f}（全部 T）"]
    res = {}
    for tag, ix_T, key in [("全部靶点", np.arange(len(T)), "all"), ("分诊子集 ρ̃ > 0.1", np.where(tri)[0], "tri")]:
        ee, rr = e[ix_T], rho[ix_T]
        boot = [rng.integers(0, len(ix_T), len(ix_T)) for _ in range(N_BOOT)]
        lines.append(f"\n### {tag}（n = {len(ix_T)}）\n{'方法':<16}{'边际':>20}{'低档':>20}{'中档':>8}{'高档':>8}"
                     f"{'有信息':>18}{'上界中位':>9}{'AUGRC':>8}")
        for k in METHODS:
            pt, lo, hi, med, ag = metrics(z[f"up_{key}|{k}"], ee, rr, boot)
            res[(key, k)] = (pt, lo, hi)
            lines.append(f"{k:<16}{pt[0]:>7.3f} [{lo[0]:.3f},{hi[0]:.3f}]{pt[1]:>7.3f} [{lo[1]:.3f},{hi[1]:.3f}]"
                         f"{pt[2]:>8.3f}{pt[3]:>8.3f}{pt[4]:>7.3f} [{lo[4]:.2f},{hi[4]:.2f}]{med:>9.3f}{ag:>8.3f}")
        good = (1 - ee) > thr_r
        for name in ("model", "nocell"):
            sel = z[f"sel_{key}|{name}"]
            fdp = float((~good[sel]).mean()) if sel.any() else 0.0
            pw = float((sel & good).sum() / max(good.sum(), 1))
            res[(key, "sel", name)] = (fdp, pw)
            lines.append(f"选择 {name:<7} FDP {fdp:.3f}  功效 {pw:.3f}  选中 {int(sel.sum())} / 好预测 {int(good.sum())}")
    rho_s = spearmanr(rt, rho)[0]
    fa, pa = res[("all", "sel", "nocell")]
    pm = res[("all", "sel", "model")][1]
    t_n, t_s = res[("tri", "NCP-nocell")][0], res[("tri", "SCP")][0]
    ends = [("P1 全部靶点选择：FDP ≤ 0.25 且功效 ≥ 2 × 仅模型侧", fa <= 0.25 and pa >= 2 * pm, f"FDP {fa:.3f}，功效 {pa:.3f} 对 {pm:.3f}"),
            ("P2a 分诊子集低档覆盖 ≥ 0.85 且比 SCP 高 ≥ 0.03", t_n[1] >= 0.85 and t_n[1] - t_s[1] >= 0.03, f"{t_n[1]:.3f} 对 SCP {t_s[1]:.3f}"),
            ("P2b 分诊子集有信息比例 ≥ 0.10", t_n[4] >= 0.10, f"{t_n[4]:.3f}（SCP {t_s[4]:.3f}）"),
            ("P3 NCP-nocell 边际覆盖 ≥ 0.87（全部与分诊）", min(res[("all", "NCP-nocell")][0][0], t_n[0]) >= 0.87,
             f"{res[('all', 'NCP-nocell')][0][0]:.3f} / {t_n[0]:.3f}"),
            ("P4 Spearman(ρ̃, ρ̂) ≥ 0.5", rho_s >= 0.5, f"{rho_s:.3f}")]
    lines.append("\n### 预注册终点")
    lines += [f"{'达到' if ok else '未达到'}  {name}：{val}" for name, ok, val in ends]
    if "x_rho_k562" not in d.df:  # 只有 K562 全基因组筛选有这一分层
        return finish(ds, lines)
    has = np.isfinite(d.df["x_rho_k562"].to_numpy()[T])
    u = z["up_all|NCP-nocell"]
    lines.append(f"\n分层（次要）：有 K562 essential 先验 {has.sum()} 个，覆盖 {np.mean(e[has] <= u[has]):.3f}、有信息 "
                 f"{np.mean(u[has] < INFO):.2f}；无该先验 {(~has).sum()} 个，覆盖 {np.mean(e[~has] <= u[~has]):.3f}、"
                 f"有信息 {np.mean(u[~has] < INFO):.2f}")
    finish(ds, lines)


def finish(ds, lines):
    txt = "\n".join(lines)
    print(txt)
    (OUT / f"unblind_{ds}.txt").write_text(txt + "\n")


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "leaktest"
    ds = sys.argv[2] if len(sys.argv) > 2 else ("k562" if mode == "leaktest" else "k562_gwps")
    {"freeze": freeze, "unblind": unblind, "leaktest": leaktest}[mode](ds)
