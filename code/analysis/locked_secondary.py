"""
locked_secondary.py —— 第二轮审稿 R1-M2 / R2-M6 / R3-M4：锁定检验的预先指定次要分析与同细胞系先验的影响。

方案（plan/prospective_protocol.md 第 7 节）预先指定的次要分析：按测试扰动是否有 K562 essential 先验分层。
这里在冻结划分上报告：
  A  冻结输出（全部先验来源）：5 个终点在全部 T 上、以及分别在"有 / 无 K562 essential 先验"的 T 上
  B  去掉 K562 essential 先验来源（来源 = RPE1、HepG2、Jurkat、X-Atlas HCT116 / HEK293T 全基因组），同一划分、同一代码
     （freeze_core 在遮盖 T 后运行），同样报告 5 个终点及两组分层。B 不是预先指定的分析，用于回答同细胞系先验贡献多少
运行：python -I -B code/analysis/locked_secondary.py
输出：results/prospective/locked_secondary.txt
"""
import pathlib
import sys

import numpy as np
from scipy.stats import spearmanr

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import c3_data as cd  # noqa: E402
import k562_phase3_minimal as p3  # noqa: E402
import prospective as pr  # noqa: E402

NOK = "k562_gwps:rpe1+hepg2+jurkat+hct116_gw+hek293t_gw"


def endpoints(z, d_full, T, sub):
    """z：冻结输出字典；sub：T 内的布尔子集。返回终点数值（与 prospective.unblind 相同的定义）。"""
    e = 1 - p3.rowcorr(np.asarray(z["pred"], float), d_full.D[T], d_full.mask[T])
    rho = d_full.df.rho.to_numpy()[T]
    rt, tri, thr_r = np.asarray(z["rho_t"]), np.asarray(z["triage"]), float(z["thr_r"])
    out = {"n": int(sub.sum()), "n_tri": int((sub & tri).sum()), "rho_s": spearmanr(rt[sub], rho[sub])[0]}
    for key, ix in [("all", sub), ("tri", sub[tri])]:
        u_all = {k: np.asarray(z[f"up_{key}|{k}"]) for k in ("SCP", "NCP-nocell")}
        ee = e if key == "all" else e[tri]
        rr = rho if key == "all" else rho[tri]
        edges = np.quantile(rr[ix], [1 / 3, 2 / 3])  # 子集内三档
        low = np.digitize(rr[ix], edges) == 0
        for k, u in u_all.items():
            cov = ee[ix] <= u[ix]
            out[f"{key}|{k}|marg"] = cov.mean()
            out[f"{key}|{k}|low"] = cov[low].mean()
            out[f"{key}|{k}|info"] = np.mean(u[ix] < pr.INFO)
        good = (1 - ee) > thr_r
        for name in ("model", "nocell"):
            sel = np.asarray(z[f"sel_{key}|{name}"])
            s, g = sel[ix], good[ix]
            out[f"{key}|sel_{name}|fdp"] = float((~g[s]).mean()) if s.any() else 0.0
            out[f"{key}|sel_{name}|power"] = float((s & g).sum() / max(g.sum(), 1))
    return out


def fmt(lab, o):
    ok = lambda b: "达到" if b else "未达到"  # noqa: E731
    p1 = o["all|sel_nocell|fdp"] <= 0.25 and o["all|sel_nocell|power"] >= 2 * o["all|sel_model|power"]
    p2a = o["tri|NCP-nocell|low"] >= 0.85 and o["tri|NCP-nocell|low"] - o["tri|SCP|low"] >= 0.03
    p2b = o["tri|NCP-nocell|info"] >= 0.10
    p3_ = min(o["all|NCP-nocell|marg"], o["tri|NCP-nocell|marg"]) >= 0.87
    p4 = o["rho_s"] >= 0.5
    return (f"{lab}（n = {o['n']}，分诊 {o['n_tri']}）：P1 {ok(p1)} FDP {o['all|sel_nocell|fdp']:.3f} 功效 {o['all|sel_nocell|power']:.3f} "
            f"对 {o['all|sel_model|power']:.3f}；P2a {ok(p2a)} {o['tri|NCP-nocell|low']:.3f} 对 SCP {o['tri|SCP|low']:.3f}；"
            f"P2b {ok(p2b)} {o['tri|NCP-nocell|info']:.3f}；P3 {ok(p3_)} {o['all|NCP-nocell|marg']:.3f} / {o['tri|NCP-nocell|marg']:.3f}；"
            f"P4 {ok(p4)} {o['rho_s']:.3f}；全部靶点低档 NCP-nocell {o['all|NCP-nocell|low']:.3f} 对 SCP {o['all|SCP|low']:.3f}")


def main():
    full = cd.load("k562_gwps")
    P, B, T = pr.split(len(full.df))
    has = np.isfinite(full.df["x_rho_k562"].to_numpy(float))[T]
    z = dict(np.load(pr.OUT / "frozen_k562_gwps.npz", allow_pickle=False))
    lines = ["锁定检验的次要分析（冻结划分；P 3,074、B 1,921、T 2,689）。分层 = 测试扰动的基因是否在 K562 essential 筛选中测过。",
             "终点判定线与预注册相同；子集内的终点只作描述（样本量不同，未预设）。", "", "### A 冻结输出（全部先验来源；预先指定）"]
    for lab, sub in [("全部 T", np.ones(len(T), bool)), ("有 K562 essential 先验", has), ("无 K562 essential 先验", ~has)]:
        lines.append(fmt(lab, endpoints(z, full, T, sub)))
    nok = cd.load(NOK)
    assert list(nok.df.target) == list(full.df.target)
    zb = pr.freeze_core(pr.blind(nok, T), P, B, T)
    lines += ["", "### B 去掉 K562 essential 先验来源（同一划分；揭盲后分析）"]
    for lab, sub in [("全部 T", np.ones(len(T), bool)), ("有 K562 essential 先验（但未使用）", has), ("无 K562 essential 先验", ~has)]:
        lines.append(fmt(lab, endpoints(zb, full, T, sub)))
    txt = "\n".join(lines)
    print(txt)
    (pr.OUT / "locked_secondary.txt").write_text(txt + "\n")


if __name__ == "__main__":
    main()
