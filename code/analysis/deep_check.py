"""
deep_check.py —— 审稿意见 R2-M9 / R3-M3：深度模型按默认 / 官方设定重训第 0 折后，准确度与置信度—准确度关系是否改变。

比较（同一测试扰动、同一观测量 obs_bundle.npz：全部细胞的伪 bulk）：
  原设定 data/gears_k562_local/fold0_seed0.npz（GEARS 10 epoch）、data/scgpt_k562/fold0_seed0.npz（scGPT，MPS，注意力 dropout 0，
  ≤ 10 epoch 早停，对照池 100，MC 池 20）
  新设定 data/deep_revision/gears20/fold0_seed0.npz（GEARS 20 epoch = 默认）、data/deep_revision/scgpt_official/fold0_seed0.npz
  （scGPT 15 epoch 不早停，注意力 dropout 0.2，对照池 300，MC 池 50）；若有全部细胞训练的版本也一并比较
报告：r 中位、r_c 中位、Spearman(r, ρ̂)、Spearman(置信度, r)、AUGRC（按置信度）、两版本逐扰动 r 的 Spearman
输出：results/deep_revision/deep_check.txt
运行：.venv/bin/python -I -B code/analysis/deep_check.py
"""
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import k562_phase3_minimal as p3  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[2]
RUNS = [("GEARS 原（10 epoch，≤ 50 细胞）", "data/gears_k562_local/fold0_seed0.npz"),
        ("GEARS 默认（20 epoch，≤ 50 细胞）", "data/deep_revision/gears20/fold0_seed0.npz"),
        ("GEARS 默认（20 epoch，全部细胞）", "data/deep_revision/gears20_full/fold0_seed0.npz"),
        ("scGPT 原（MPS，注意力 dropout 0）", "data/scgpt_k562/fold0_seed0.npz"),
        ("scGPT 官方（注意力 dropout 0.2，15 epoch）", "data/deep_revision/scgpt_official/fold0_seed0.npz"),
        ("scGPT 官方（全部细胞）", "data/deep_revision/scgpt_full/fold0_seed0.npz")]


def main():
    z = np.load(ROOT / "data" / "gears_k562_local" / "obs_bundle.npz", allow_pickle=True)
    conds, genes = z["conds"].astype(str), z["genes"].astype(str)
    gi = {g: i for i, g in enumerate(genes)}
    ci = {c: i for i, c in enumerate(conds)}
    D = z["mean"].astype(float) - z["ctrl"].astype(float)
    H0, H1 = z["h0"].astype(float) - z["ctrl0"], z["h1"].astype(float) - z["ctrl1"]
    mask = np.ones(D.shape, bool)
    for i, g in enumerate(z["pert_gene"].astype(str)):
        if g in gi:
            mask[i, gi[g]] = False
    rho = p3.sb(p3.rowcorr(H0, H1, mask))
    mu = D.mean(0)  # 中心化参照（全部扰动平均；只用于 r_c 的比较）
    out = ["版本 | n | r 中位 | r_c 中位 | ρs(r, ρ̂) | ρs(置信度, r) | AUGRC（置信度 / 随机）"]
    base = {}
    for name, f in RUNS:
        fp = ROOT / f
        if not fp.exists():
            out.append(f"{name}：尚无结果（{f}）")
            continue
        r_ = np.load(fp, allow_pickle=True)
        idx = np.array([ci[c] for c in r_["conds"].astype(str)])
        P = r_["pred"].astype(float) - z["ctrl"].astype(float)
        m = mask[idx]
        r = p3.rowcorr(P, D[idx], m)
        rc = p3.rowcorr(P - mu, D[idx] - mu, m)
        unc = r_["unc"].astype(float)
        ok = rho[idx] > 0.1
        e = 1 - r
        out.append(f"{name} | {len(idx)} | {np.median(r):.3f} | {np.median(rc):.3f} | {p3.spearman(r[ok], rho[idx][ok]):.2f} | "
                   f"{p3.spearman(unc[ok], r[ok]):+.2f} | {p3.augrc(unc[ok], e[ok]):.3f} / {np.mean(e[ok]) * (ok.sum() + 1) / (2 * ok.sum()):.3f}")
        key = name.split()[0]
        if key in base:
            common = np.intersect1d(base[key][0], idx)
            a = dict(zip(base[key][0], base[key][1]))
            b = dict(zip(idx, r))
            out.append(f"   与原版本逐扰动 r 的 Spearman {p3.spearman(np.array([a[c] for c in common]), np.array([b[c] for c in common])):.2f}（{len(common)} 个）")
        else:
            base[key] = (idx, r)
    txt = "\n".join(out)
    print(txt)
    (ROOT / "results" / "deep_revision" / "deep_check.txt").write_text(txt + "\n")


if __name__ == "__main__":
    main()
