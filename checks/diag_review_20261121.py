"""
diag_review_20261121.py —— 代码审查诊断（2026-11-21）
目的：检验 test_synthetic.py 没有覆盖到的 4 个疑点，判断是真问题还是可忽略，并给出量级。
不修改 pertceil.py；只调用它的函数，必要处在本脚本内写对照实现。
运行：python -I diag_review_20261121.py   （约 1 分钟）

疑点
  D1  eta 的 min_rho=0.5 过滤：两种天花板下被保留的靶基因集合不同，中位数比较是否有选择偏差
  D2  对照细胞自身也有克隆结构（对照 guide 也是低 MOI 转导）时，按细胞随机拆对照是否残留膨胀
  D3  同一靶基因的不同 guide 效力不同 / 有脱靶时，sgRNA 级信度是否低估真值（与克隆效应混淆）
  D4  0.655 这个数对模拟参数（每条 guide 的克隆数）有多敏感
"""
import sys
import pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "code"))
import numpy as np
import pertceil as pc

np.set_printoptions(precision=3, suppress=True)


def header(s):
    print("\n" + "=" * 70 + "\n" + s + "\n" + "=" * 70)


# ------------------------------------------------------------------
# D1  eta 过滤造成的选择偏差（复用 test_synthetic 第 1 部分的设定）
# ------------------------------------------------------------------
header("D1  min_rho=0.5 过滤下两种天花板保留的靶基因是否相同")
sim = pc.simulate_screen(seed=1)
Xc = sim["Xc"]
rows = []
for t, guides in sim["X_by_target"].items():
    if sim["is_null"][t]:
        continue
    Xall = np.vstack(list(guides.values()))
    rb, _ = pc.split_half_reliability(Xall, Xc, n_rep=50, split_control=True, seed=0)
    rd, _, _ = pc.guide_reliability(guides, Xc, n_ctrl_rep=10, seed=0)
    obs = Xall.mean(0) - Xc.mean(0)
    tr = pc.pearson(sim["true_effect"][t], obs) ** 2
    rows.append((rb, rd, tr))
rb, rd, tr = np.array(rows).T
eta_b = np.array([pc.ceiling_efficiency(np.sqrt(t), r) for t, r in zip(tr, rb)])
eta_d = np.array([pc.ceiling_efficiency(np.sqrt(t), r) for t, r in zip(tr, rd)])
keep_b, keep_d = ~np.isnan(eta_b), ~np.isnan(eta_d)
both = keep_b & keep_d
print(f"有效应靶基因 {len(tr)} 个；随机对半保留 {keep_b.sum()}，sgRNA 级保留 {keep_d.sum()}，两者都保留 {both.sum()}")
print(f"各自集合上的中位 eta：随机 {np.nanmedian(eta_b):.3f} / sgRNA {np.nanmedian(eta_d):.3f}  （= test_synthetic 报告值）")
print(f"共同集合上的中位 eta：随机 {np.median(eta_b[both]):.3f} / sgRNA {np.median(eta_d[both]):.3f}")
# 不过滤（min_rho=0）时
eta_d0 = np.array([pc.ceiling_efficiency(np.sqrt(t), r, min_rho=1e-9) for t, r in zip(tr, rd)])
print(f"sgRNA 级不过滤时中位 eta：{np.nanmedian(eta_d0):.3f}（rho<=0 的仍为 nan：{np.isnan(eta_d0).sum()} 个）")
# 被 sgRNA 级过滤掉的靶基因，其真实信度
drop = keep_b & ~keep_d
if drop.any():
    print(f"仅被 sgRNA 级过滤掉的 {drop.sum()} 个靶基因：真实信度中位 {np.median(tr[drop]):.3f}")


# ------------------------------------------------------------------
# 共用：带"对照克隆"和"guide 异质性"的扩展模拟
# ------------------------------------------------------------------
def sim_ext(seed=0, n_genes=400, n_targets=60, guides_per_target=3, cells_per_guide=80,
            clones_per_guide=5, clone_sd=0.35, noise_sd=1.0, frac_null=0.3,
            n_ctrl_guides=20, ctrl_cells_per_guide=40, ctrl_clone_sd=0.35,
            guide_scale=None, offtarget_sd=0.0, spec_sd=0.6, spec_frac=0.1, global_scale=0.25):
    """与 pc.simulate_screen 相同的生成逻辑，额外允许：
    - 对照细胞来自 n_ctrl_guides 条对照 guide，每条也只有少数克隆（ctrl_clone_sd>0）
    - guide_scale：每条 guide 的效力系数列表（例如 [1, 0.6, 0.2]）
    - offtarget_sd：每条 guide 独有的脱靶效应（稀疏，同样的 spec_frac）"""
    rng = np.random.default_rng(seed)
    base = rng.normal(0, 1, n_genes)
    gdir = rng.normal(0, 1, n_genes); gdir /= np.linalg.norm(gdir)

    def clonal_cells(n_cells, mean_vec, csd):
        offs = rng.normal(0, csd, (clones_per_guide, n_genes))
        p = rng.dirichlet(np.full(clones_per_guide, 0.8))
        cid = rng.choice(clones_per_guide, size=n_cells, p=p)
        return mean_vec + offs[cid] + rng.normal(0, noise_sd, (n_cells, n_genes))

    ctrl_by_guide = {f"NT{j:02d}": clonal_cells(ctrl_cells_per_guide, base, ctrl_clone_sd)
                     for j in range(n_ctrl_guides)}
    out = {}
    for t in range(n_targets):
        null = bool(rng.random() < frac_null)
        if null:
            eff = np.zeros(n_genes)
        else:
            mask = rng.random(n_genes) < spec_frac
            spec = np.where(mask, rng.normal(0, spec_sd, n_genes), 0.0)
            eff = rng.gamma(2.0, 0.2) * global_scale * np.sqrt(n_genes) * gdir + spec
        scales = guide_scale if guide_scale is not None else [1.0] * guides_per_target
        guides, geff = {}, []
        for g, s in enumerate(scales):
            off = np.where(rng.random(n_genes) < spec_frac,
                           rng.normal(0, offtarget_sd, n_genes), 0.0) if offtarget_sd > 0 else 0.0
            e_g = s * eff + off
            geff.append(e_g)
            guides[f"T{t:03d}_g{g}"] = clonal_cells(cells_per_guide, base + e_g, clone_sd)
        # 靶基因层面的"真实效应"= 各 guide 真实效应按细胞数加权平均（等细胞数即简单平均）
        # eff_on：只含靶向效应（不含脱靶），用于"按靶基因身份预测"这一估计目标的真值
        out[f"T{t:03d}"] = dict(guides=guides, eff=np.mean(geff, 0), eff_on=eff, null=null)
    return ctrl_by_guide, out


def partition_rel_ctrl_by_guide(groups, ctrl_by_guide, seed=0, min_cells=10):
    """对照按"对照 guide"拆成 k 份（而不是按细胞随机拆），其余与 pc.partition_reliability 相同。"""
    rng = np.random.default_rng(seed)
    groups = [g for g in groups if g.shape[0] >= min_cells]
    k = len(groups)
    names = rng.permutation(list(ctrl_by_guide))
    parts = np.array_split(names, k)
    deltas = [Xg.mean(0) - np.vstack([ctrl_by_guide[n] for n in p]).mean(0)
              for Xg, p in zip(groups, parts)]
    rs = [pc.pearson(deltas[i], deltas[j]) for i in range(k) for j in range(i + 1, k)]
    r = float(np.nanmedian(rs))
    return pc.spearman_brown(r, k), r, k


def split_half_ctrl_by_guide(Xp, ctrl_by_guide, n_rep=50, seed=0):
    rng = np.random.default_rng(seed)
    names = list(ctrl_by_guide)
    rs = []
    for _ in range(n_rep):
        ip = rng.permutation(Xp.shape[0]); h = Xp.shape[0] // 2
        nm = rng.permutation(names); hc = len(nm) // 2
        c1 = np.vstack([ctrl_by_guide[n] for n in nm[:hc]]).mean(0)
        c2 = np.vstack([ctrl_by_guide[n] for n in nm[hc:2 * hc]]).mean(0)
        rs.append(pc.pearson(Xp[ip[:h]].mean(0) - c1, Xp[ip[h:2 * h]].mean(0) - c2))
    r = float(np.median(rs))
    return pc.spearman_brown(r, 2), r


def run_targets(ctrl_by_guide, targets, ctrl_mode="cell", null_only=False):
    """ctrl_mode='cell'：现有代码（对照按细胞随机拆）；'guide'：对照按对照 guide 拆。"""
    Xc = np.vstack(list(ctrl_by_guide.values()))
    res = []
    for t, d in targets.items():
        if null_only and not d["null"]:
            continue
        guides = d["guides"]
        Xall = np.vstack(list(guides.values()))
        if ctrl_mode == "cell":
            rb, _ = pc.split_half_reliability(Xall, Xc, n_rep=30, split_control=True, seed=0)
            rd, _, _ = pc.guide_reliability(guides, Xc, n_ctrl_rep=10, seed=0)
        else:
            rb, _ = split_half_ctrl_by_guide(Xall, ctrl_by_guide, n_rep=30, seed=0)
            rd = float(np.median([partition_rel_ctrl_by_guide(list(guides.values()), ctrl_by_guide, seed=s)[0]
                                  for s in range(10)]))
        obs = Xall.mean(0) - Xc.mean(0)
        tr = 0.0 if d["null"] else pc.pearson(d["eff"], obs) ** 2
        tr_on = 0.0 if d["null"] else pc.pearson(d["eff_on"], obs) ** 2
        res.append((d["null"], rb, rd, tr, tr_on))
    return np.array(res, float)


# ------------------------------------------------------------------
# D2  对照克隆结构
# ------------------------------------------------------------------
header("D2  对照也有克隆结构时（20 条对照 guide × 40 细胞，每条 5 个克隆）")
for csd in [0.0, 0.35]:
    cbg, tg = sim_ext(seed=3, ctrl_clone_sd=csd)
    for mode in ["cell", "guide"]:
        R = run_targets(cbg, tg, ctrl_mode=mode)
        nl = R[:, 0] == 1  # 列：null, 随机对半, sgRNA 级, 真值A, 真值B
        print(f"对照克隆 sd={csd:.2f} | 对照拆分方式={'按细胞随机(现有代码)' if mode == 'cell' else '按对照 guide'} | "
              f"零效应: 随机对半 {np.median(R[nl, 1]):.3f}, sgRNA 级 {np.median(R[nl, 2]):.3f} (真值 0) | "
              f"有效应: sgRNA 级 {np.median(R[~nl, 2]):.3f} vs 真值 {np.median(R[~nl, 3]):.3f}")


# ------------------------------------------------------------------
# D3  guide 效力差异 / 脱靶（关掉克隆，单独看 guide 异质性）
# ------------------------------------------------------------------
header("D3  无克隆（clone_sd=0）时，guide 异质性对 sgRNA 级信度的影响")
cases = [("三条 guide 等效（基线）", dict()),
         ("效力 1 / 0.6 / 0.2", dict(guide_scale=[1.0, 0.6, 0.2])),
         ("各 guide 有独立脱靶 sd=0.6", dict(offtarget_sd=0.6)),
         ("效力差异 + 脱靶", dict(guide_scale=[1.0, 0.6, 0.2], offtarget_sd=0.6))]
for name, kw in cases:
    cbg, tg = sim_ext(seed=4, clone_sd=0.0, ctrl_clone_sd=0.0, **kw)
    R = run_targets(cbg, tg, ctrl_mode="cell")
    nl = R[:, 0] == 1
    rb, rd, tr, tr_on = R[~nl, 1], R[~nl, 2], R[~nl, 3], R[~nl, 4]
    print(f"{name:<24} 有效应靶基因中位: 随机对半 {np.median(rb):.3f} | sgRNA 级 {np.median(rd):.3f} | "
          f"真值A {np.median(tr):.3f} | 真值B {np.median(tr_on):.3f} | "
          f"sgRNA−A {np.median(rd - tr):+.3f} | sgRNA−B {np.median(rd - tr_on):+.3f}")
print("真值A：脱靶也算信号（目标 = 预测这批 guide 的观测效应）")
print("真值B：只有靶向效应算信号（目标 = 仅凭靶基因身份预测；脱靶对模型不可知）")
print("说明：无克隆时随机对半应 ≈ 真值A；若 sgRNA 级明显低于对应真值，说明'随机 − sgRNA'的差距里混有 guide 异质性，"
      "不能全部归因于克隆。")


# ------------------------------------------------------------------
# D4  克隆数敏感性
# ------------------------------------------------------------------
header("D4  每条 guide 的克隆数对零效应靶基因随机对半信度的影响（clone_sd=0.35）")
for ncl in [2, 5, 20, 80]:
    s = pc.simulate_screen(seed=1, clones_per_guide=ncl)
    vals_b, vals_d = [], []
    for t, guides in s["X_by_target"].items():
        if not s["is_null"][t]:
            continue
        Xall = np.vstack(list(guides.values()))
        vals_b.append(pc.split_half_reliability(Xall, s["Xc"], n_rep=30, seed=0)[0])
        vals_d.append(pc.guide_reliability(guides, s["Xc"], n_ctrl_rep=5, seed=0)[0])
    print(f"每条 guide {ncl:>2} 个克隆：零效应靶基因 随机对半 {np.median(vals_b):.3f} | sgRNA 级 {np.median(vals_d):.3f}")
print("说明：0.655 是 5 个克隆这一参数下的值；真实数据中每条 guide 的有效克隆数未知，膨胀幅度需要在真实数据上测。")
