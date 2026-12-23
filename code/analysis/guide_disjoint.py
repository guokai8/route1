"""
guide_disjoint.py —— 审稿意见 R2-M4：随机对半信度是否把 guide 特异成分算作信度。

结论（2026-12-03 核对 guide 名称）：这些筛选每个转录起始位点只有一个构建体；有两个构建体的约 120–135 个靶基因，
两个构建体分别靶向不同的启动子（Replogle 名称后缀 -P1 / -P2，X-Atlas 为 P1 / P2 或不同转录本），通常只有一个启动子活跃。
因此下面的"guide 不相交信度"并不度量 guide 特异成分（两构建体本来就不该一致），只作记录；guide 不相交信度在这些筛选中无法计算。
原计划：K562（Replogle）、HCT116、HEK293T（X-Atlas）中约 120–135 个靶基因有两个构建体。对这些靶基因：
  guide 不相交信度 = 两条 guide 各自全部细胞的响应之间的相关，Spearman–Brown 校正（两条 guide 合并的信度）；
  随机对半信度 = 合并两条 guide 后的随机两半（主分析所用）。
guide 特异成分（脱靶、guide 本身的效应、敲低效率差异）只进入随机对半、不进入 guide 不相交两半；
但敲低效率不同的真实差异也会降低 guide 不相交信度，所以它是下界。
另报告两条 guide 的效应大小比（敲低效率差异的代理）与两种信度之差的关系。
输出：results/c2_revision/guide_disjoint.txt
运行：.venv/bin/python -I -B code/analysis/guide_disjoint.py
"""
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import c3_data as cd  # noqa: E402
import k562_phase3_minimal as p3  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[2]


def pear(a, b):
    a, b = a - a.mean(), b - b.mean()
    return float(a @ b / np.sqrt((a @ a) * (b @ b)))


def main():
    lines = ["筛选 | 靶基因 | 随机对半 ρ̂ 中位 | guide 不相交 ρ̂ 中位 | 差值中位 [四分位] | Spearman(两者) | "
             "Spearman(差值, |log 效应比|)"]
    for ds in ["k562", "hct116", "hek293t"]:
        z = np.load(cd.DATASETS[ds], allow_pickle=True)
        S, N = z["S"].astype(float), z["N"].astype(int)
        tgt, genes = z["guide_target"].astype(str), z["genes"].astype(str)
        if "NB" in z.files:
            S = p3.batch_matched(z, S)
            S = p3.ntc_regression(z, S, 1)
        ctrl = tgt == "non-targeting"
        c_all = S[ctrl].sum((0, 1)) / N[ctrl].sum()
        c0, c1 = S[ctrl][:, 0].sum(0) / N[ctrl][:, 0].sum(), S[ctrl][:, 1].sum(0) / N[ctrl][:, 1].sum()
        gi = {g: i for i, g in enumerate(genes)}
        # 零分布：非靶向 guide（每条 ≥ 20 个细胞）响应范数的 95% 分位，作为"有效敲低"的阈值
        nk = np.where(ctrl & (N.sum(1) >= 20))[0]
        null = [np.linalg.norm(S[k].sum(0) / N[k].sum() - c_all) for k in nk]
        thr = np.quantile(null, 0.95)
        rh, rg, lr, both = [], [], [], []
        for t in sorted(set(tgt[~ctrl])):
            ks = np.where(tgt == t)[0]
            if len(ks) < 2 or N[ks].sum(1).min() < 20 or N[ks].sum(0).min() < 10:
                continue
            ks = ks[np.argsort(-N[ks].sum(1))][:2]
            m = np.ones(len(genes), bool)
            if t in gi:
                m[gi[t]] = False
            s, n = S[ks].sum(0), N[ks].sum(0)
            h0, h1 = s[0] / n[0] - c0, s[1] / n[1] - c1
            ra, rb = (S[ks[0]].sum(0) / N[ks[0]].sum() - c_all), (S[ks[1]].sum(0) / N[ks[1]].sum() - c_all)
            rh.append(p3.sb(pear(h0[m], h1[m])))
            rg.append(p3.sb(pear(ra[m], rb[m])))
            lr.append(abs(np.log(np.linalg.norm(ra[m]) / np.linalg.norm(rb[m]))))
            both.append(min(np.linalg.norm(ra[m]), np.linalg.norm(rb[m])) > thr)
        rh, rg, lr, both = map(np.array, (rh, rg, lr, both))
        d = rh - rg
        lines.append(f"{ds:<8}| {len(rh):>4} | {np.median(rh):.3f} | {np.median(rg):.3f} | {np.median(d):+.3f} "
                     f"[{np.quantile(d, .25):+.3f}, {np.quantile(d, .75):+.3f}] | {p3.spearman(rh, rg):.2f} | {p3.spearman(d, lr):+.2f}")
        b = both
        lines.append(f"         两条 guide 均超过非靶向 95% 分位效应（{b.sum()} 个）：随机对半 {np.median(rh[b]):.3f}，guide 不相交 {np.median(rg[b]):.3f}；"
                     f"至少一条未超过（{(~b).sum()} 个）：随机对半 {np.median(rh[~b]):.3f}，guide 不相交 {np.median(rg[~b]):.3f}")
        print(lines[-2], lines[-1], sep="\n", flush=True)
    lines.append("注意：两个构建体靶向不同启动子（-P1 / -P2），一致性低是预期的；这不是 guide 特异膨胀的检验。")
    (ROOT / "results" / "c2_revision" / "guide_disjoint.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
