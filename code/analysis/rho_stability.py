"""
rho_stability.py —— 审稿意见 R1-m6：随机对半信度 ρ̂ 与三档划分的稳定性。

随机半在聚合时固定（每个细胞一个随机比特），无法重新抽半；这里对读出基因做自助重抽样（50 次），重算每个扰动的 ρ̂，
报告 ρ̂ 的自助标准差中位数、与原值的 Spearman，以及三档归属与原三档一致的比例（与 Cohen κ）。
输出：results/c2_revision/rho_stability.txt
运行：.venv/bin/python -I -B code/analysis/rho_stability.py
"""
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import c3_data as cd  # noqa: E402
import k562_phase3_minimal as p3  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[2]


def kappa(a, b, k=3):
    po = np.mean(a == b)
    pe = sum(np.mean(a == i) * np.mean(b == i) for i in range(k))
    return (po - pe) / (1 - pe)


def main():
    lines = ["筛选 | ρ̂ 自助 SD 中位 | Spearman(自助 ρ̂, 原 ρ̂) 中位 | 三档一致比例 | Cohen κ | 最低档一致比例"]
    rng = np.random.default_rng(0)
    for ds in ["k562", "rpe1", "hepg2", "jurkat", "hct116", "hek293t"]:
        base = ds
        ntc = 1 if base in cd.XATLAS else 0
        df, D, H0, H1, genes, _ = p3.load(cd.DATASETS[base], ntc_pcs=ntc)
        keep = df.gene_idx.to_numpy() >= 0
        H0, H1, gi = H0[keep], H1[keep], df.gene_idx.to_numpy()[keep]
        mask = np.ones(H0.shape, bool)
        mask[np.arange(len(gi)), gi] = False
        rho = p3.sb(p3.rowcorr(H0, H1, mask))
        ok = np.isfinite(rho)
        H0, H1, mask, rho = H0[ok], H1[ok], mask[ok], rho[ok]
        t0 = np.digitize(rho, np.quantile(rho, [1 / 3, 2 / 3]))
        B = []
        for _ in range(50):
            g = rng.integers(0, H0.shape[1], H0.shape[1])
            B.append(p3.sb(p3.rowcorr(H0[:, g], H1[:, g], mask[:, g])))
        B = np.array(B)
        sd = np.nanstd(B, axis=0)
        sp = [p3.spearman(b, rho) for b in B]
        tb = [np.digitize(b, np.quantile(b, [1 / 3, 2 / 3])) for b in B]
        agree = [np.mean(t == t0) for t in tb]
        low = [np.mean(t[t0 == 0] == 0) for t in tb]
        lines.append(f"{ds:<8}| {np.median(sd):.3f} | {np.median(sp):.3f} | {np.mean(agree):.3f} | "
                     f"{np.mean([kappa(t, t0) for t in tb]):.3f} | {np.mean(low):.3f}")
        print(lines[-1], flush=True)
    (ROOT / "results" / "c2_revision" / "rho_stability.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
