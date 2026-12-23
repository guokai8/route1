"""
ceiling_classes.py —— 第二轮审稿 R2-M1 / M3 / M4 / M7（R3-M2）：上限图谱区分"没有响应 / 敲低失败"与"有响应但测不准"，
并检验上限对读出基因集与 NTC 回归的敏感性。

每个全基因组筛选（K562 全基因组；X-Atlas HCT116 / HEK293T 全基因组），每个靶基因计算：
  敲低     靶基因自身在扰动细胞中的平均表达相对对照（未校正的 log1p CP10K 均值换回线性尺度：1 − expm1(扰动) / expm1(对照)）；
           对照中平均 log 表达 < MIN_BASAL 的靶基因记为"敲低不可测"
  响应     不依赖对半一致性的检验：T = n · ‖Δ‖²（全部细胞的响应，去掉靶基因本身；X-Atlas 为批次匹配、不做 NTC 回归的版本）；
           零分布 = 非靶向 guide 的同一统计量（留一对照）；T 超过零分布 99% 分位记为"有可检测响应"（约 1% 假阳性）
  上限     √max(ρ̂, 0)，ρ̂ 与主分析相同（X-Atlas 做 NTC 回归）；另算不做 NTC 回归、对照中表达最高的 2,000 / 5,000 个读出基因、
           三个筛选共有的读出基因四个版本
  所需细胞 有响应且 0 < ρ̂ < 0.25 的靶基因，按 Spearman–Brown 让 ρ̂ 达到 0.25（上限 0.5）所需的细胞倍数 k = (1 − ρ̂) / (3ρ̂)
四类：敲低（是 / 否或不可测）× 响应（有 / 无）；报告每类的数量与上限 > 0.5 的比例
运行：python -I -B code/analysis/ceiling_classes.py
输出：results/ceiling/classes_<ds>.csv（逐靶基因）、results/ceiling/classes.txt（汇总）
"""
import pathlib
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import k562_phase3_minimal as p3  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "ceiling"
SCREENS = {"K562 GW": (ROOT / "data" / "replogle2022" / "k562gwps" / "k562gwps_agg.npz", False),
           "HCT116 GW*": (ROOT / "data" / "xatlas_agg_gw" / "xatlas_hct116_agg.npz", True),
           "HEK293T GW*": (ROOT / "data" / "xatlas_agg_gw" / "xatlas_hek293t_agg.npz", True)}
ESS = ROOT / "results" / "k562_phase3" / "per_target.csv"
MIN_BASAL = 0.05     # 对照平均 log1p CP10K 低于此值时敲低不可测
KD_THR = (0.3, 0.7)  # 敲低阈值（主 0.3，敏感性 0.7）
NULL_Q = 0.99


def rowcorr(A, B):
    A = A - A.mean(1, keepdims=True)
    B = B - B.mean(1, keepdims=True)
    return (A * B).sum(1) / np.sqrt((A * A).sum(1) * (B * B).sum(1))


def target_sums(S, N, tgt, names):
    """guide 级的和 → 靶基因级（两半分开）。"""
    idx = {t: i for i, t in enumerate(names)}
    code = np.array([idx.get(t, -1) for t in tgt])
    keep = code >= 0
    St = np.zeros((len(names), 2, S.shape[2]))
    Nt = np.zeros((len(names), 2))
    np.add.at(St, code[keep], S[keep])
    np.add.at(Nt, code[keep], N[keep])
    return St, Nt


def reliability(St, Nt, ctrl_sum, ctrl_n, gi, genes_mask):
    """每个靶基因的 Spearman–Brown 信度（去掉靶基因本身；只用 genes_mask 中的读出基因）。"""
    c0, c1 = ctrl_sum[0] / ctrl_n[0], ctrl_sum[1] / ctrl_n[1]
    H0 = St[:, 0] / Nt[:, 0, None] - c0
    H1 = St[:, 1] / Nt[:, 1, None] - c1
    m = np.broadcast_to(genes_mask, H0.shape).copy()
    m[np.arange(len(gi)), gi] = False
    H0, H1 = np.where(m, H0, 0.0), np.where(m, H1, 0.0)
    # 被屏蔽的位置置 0 后，按每行有效基因数中心化
    k = m.sum(1)
    H0 = np.where(m, H0 - (H0.sum(1) / k)[:, None], 0.0)
    H1 = np.where(m, H1 - (H1.sum(1) / k)[:, None], 0.0)
    r = (H0 * H1).sum(1) / np.sqrt((H0 * H0).sum(1) * (H1 * H1).sum(1))
    return 2 * r / (1 + r)


def analyse(name, path, xatlas, ess, common_genes):
    z = np.load(path, allow_pickle=True)
    Sraw, N = z["S"].astype(np.float64), z["N"].astype(np.int64)
    tgt, genes = z["guide_target"].astype(str), z["genes"].astype(str)
    is_ntc = tgt == "non-targeting"
    gidx = {g: i for i, g in enumerate(genes)}
    raw_ctrl = Sraw[is_ntc].sum((0, 1)) / N[is_ntc].sum()
    # 信度与响应所用的 S
    S_bm = p3.batch_matched(z, Sraw.copy()) if xatlas else Sraw
    S_main = p3.ntc_regression(z, S_bm.copy(), 1) if xatlas else S_bm
    names = sorted({t for t in tgt[~is_ntc] if t in gidx})
    gi = np.array([gidx[t] for t in names])
    out = pd.DataFrame(dict(target=names, essential=[t in ess for t in names]))
    # 敲低（未校正表达）
    St_raw, Nt = target_sums(Sraw, N, tgt, names)
    ok = (Nt > 0).all(1)
    pert = St_raw.sum(1)[np.arange(len(gi)), gi] / Nt.sum(1)
    basal = raw_ctrl[gi]
    out["basal"] = basal
    out["knockdown"] = np.where(basal >= MIN_BASAL, 1 - np.expm1(pert) / np.expm1(basal), np.nan)
    out["n_cells"] = Nt.sum(1)
    # 响应存在性：批次匹配、不做 NTC 回归；零分布 = 非靶向 guide（留一对照）
    St_bm, _ = target_sums(S_bm, N, tgt, names)
    ctrl_sum, ctrl_n = S_bm[is_ntc].sum((0, 1)), N[is_ntc].sum()
    mu = ctrl_sum / ctrl_n
    D = St_bm.sum(1) / Nt.sum(1)[:, None] - mu
    D[np.arange(len(gi)), gi] = 0.0
    out["T"] = Nt.sum(1) * (D * D).sum(1)
    ntc = np.where(is_ntc & (N.sum(1) >= 10))[0]
    Tn = []
    for k in ntc:
        nk = N[k].sum()
        mu_k = (ctrl_sum - S_bm[k].sum(0)) / (ctrl_n - nk)
        d = S_bm[k].sum(0) / nk - mu_k
        Tn.append(nk * (d @ d))
    Tn = np.array(Tn)
    thr = np.quantile(Tn, NULL_Q)
    out["response"] = out["T"] > thr
    # 信度：主版本与敏感性版本
    allg = np.ones(len(genes), bool)
    order = np.argsort(-raw_ctrl)
    top = {k: np.isin(np.arange(len(genes)), order[:k]) for k in (2000, 5000)}
    comm = np.isin(genes, list(common_genes))
    St_m, _ = target_sums(S_main, N, tgt, names)
    cs, cn = S_main[is_ntc].sum(0), N[is_ntc].sum(0)
    out["rho"] = reliability(St_m, Nt, cs, cn, gi, allg)
    out["rho_top2000"] = reliability(St_m, Nt, cs, cn, gi, top[2000])
    out["rho_top5000"] = reliability(St_m, Nt, cs, cn, gi, top[5000])
    out["rho_common"] = reliability(St_m, Nt, cs, cn, gi, comm)
    if xatlas:
        cs0, cn0 = S_bm[is_ntc].sum(0), N[is_ntc].sum(0)
        out["rho_ntc0"] = reliability(St_bm, Nt, cs0, cn0, gi, allg)
    out = out[ok].reset_index(drop=True)
    rho = out["rho"].clip(lower=1e-9)
    out["cells_multiplier"] = np.where(out.response & (out.rho > 0) & (out.rho < 0.25), (1 - rho) / (3 * rho), np.nan)
    out.to_csv(OUT / f"classes_{name.split()[0].lower()}_gw.csv", index=False)
    return out, dict(n_ntc=len(Tn), thr=thr, ntc_frac_above=float(np.mean(Tn > thr)))


def summarize(name, t, info):
    ceil = lambda col: np.sqrt(t[col].clip(lower=0))  # noqa: E731
    L = [f"\n### {name}：{len(t)} 个靶基因；零分布 {info['n_ntc']} 条非靶向 guide，99% 分位阈值 {info['thr']:.1f}"]
    kd_ok = t.knockdown.notna()
    L.append(f"敲低可测 {kd_ok.mean():.0%}；可测者敲低中位 {t.knockdown[kd_ok].median():.2f}，≥ 0.3 的比例 "
             f"{(t.knockdown[kd_ok] >= 0.3).mean():.0%}，≥ 0.7 的比例 {(t.knockdown[kd_ok] >= 0.7).mean():.0%}；有可检测响应 {t.response.mean():.0%}")
    for kthr in KD_THR:
        kd = t.knockdown >= kthr
        L.append(f"四类（敲低 ≥ {kthr}）：{'类别':<26}{'n':>6}{'占比':>7}{'上限>0.5':>9}{'上限中位':>9}")
        for lab, m in [("敲低是，有响应", kd & t.response), ("敲低是，无响应", kd & ~t.response),
                       ("敲低否 / 不可测，有响应", ~kd & t.response), ("敲低否 / 不可测，无响应", ~kd & ~t.response)]:
            c = ceil("rho")[m]
            L.append(f"{'':<16}{lab:<26}{m.sum():>6}{m.mean():>7.0%}{(c > 0.5).mean() if m.any() else np.nan:>9.2f}"
                     f"{c.median() if m.any() else np.nan:>9.2f}")
    r = t.response
    c = ceil("rho")
    L.append(f"全部靶点上限 ≤ 0.5：{(c <= 0.5).mean():.0%}；只看有响应：{(c[r] <= 0.5).mean():.0%}（n = {r.sum()}）；"
             f"有响应且敲低 ≥ 0.3：{(c[r & (t.knockdown >= 0.3)] <= 0.5).mean():.0%}")
    for lab, m in [("必需", t.essential), ("非必需", ~t.essential)]:
        L.append(f"  {lab}：有响应 {t.response[m].mean():.0%}；有响应者上限 > 0.5 {(c[m & r] > 0.5).mean():.0%}；"
                 f"无响应者上限 > 0.5 {(c[m & ~r] > 0.5).mean():.0%}")
    k = t.cells_multiplier.dropna()
    L.append(f"有响应但上限 < 0.5 的靶基因 {len(k)} 个：让上限达到 0.5 所需细胞倍数中位 {k.median():.1f}"
             f"（四分位 {k.quantile(0.25):.1f}–{k.quantile(0.75):.1f}），即中位 {(k * t.n_cells[k.index]).median():.0f} 个细胞"
             f"（现中位 {t.n_cells[k.index].median():.0f}）")
    cols = ["rho", "rho_top2000", "rho_top5000", "rho_common"] + (["rho_ntc0"] if "rho_ntc0" in t else [])
    L.append("读出基因集 / NTC 回归敏感性（上限 ≤ 0.5 的比例；必需 / 非必需的上限中位）：" + "；".join(
        f"{col} {(ceil(col) <= 0.5).mean():.0%}（{ceil(col)[t.essential].median():.2f} / {ceil(col)[~t.essential].median():.2f}）"
        for col in cols))
    return L


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    ess = set(pd.read_csv(ESS).target)
    gsets = [set(np.load(p, allow_pickle=True)["genes"].astype(str)) for p, _ in SCREENS.values()]
    common = set.intersection(*gsets)
    lines = [f"上限的四分类与敏感性（R2-M1/M3/M4/M7）；三个全基因组筛选共有读出基因 {len(common)} 个"]
    for name, (path, xatlas) in SCREENS.items():
        t, info = analyse(name, path, xatlas, ess, common)
        lines += summarize(name, t, info)
        print("\n".join(lines[-12:]), flush=True)
    (OUT / "classes.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
