"""
c3_tables.py —— 从 results/c3/ 的输出文件生成 RESULTS.md 用的 Markdown 表（避免手工抄数出错）

运行：.venv/bin/python -I -B code/analysis/c3_tables.py > results/c3/tables.md
"""
import pathlib
import re

ROOT = pathlib.Path(__file__).resolve().parents[2]
R = ROOT / "results" / "c3"
RV = R / "v3"  # 主方法 Mond-prior 的重跑（2026-12-07）；表 1–7 均取自这里，表 8（先验来源）仍来自 results/c3
WEISSMAN = ["k562", "rpe1", "hepg2", "jurkat"]
XATLAS = ["hct116", "hek293t"]  # 另一实验室（Xaira），先验 = 4 个 Weissman 筛选
DS = WEISSMAN + XATLAS
NAME = {"k562": "K562", "rpe1": "RPE1", "hepg2": "HepG2", "jurkat": "Jurkat", "hct116": "HCT116*", "hek293t": "HEK293T*"}
# 先验来源对照（随机划分）：文件名 → (目标, 先验来源说明)
XSRC = [("k562_from_hct116_hek293t", "k562", "X-Atlas"), ("rpe1_from_hct116_hek293t", "rpe1", "X-Atlas"),
        ("hepg2_from_hct116_hek293t", "hepg2", "X-Atlas"), ("jurkat_from_hct116_hek293t", "jurkat", "X-Atlas"),
        ("hct116_from_hek293t", "hct116", "HEK293T"), ("hek293t_from_hct116", "hek293t", "HCT116")]


def sections(path):
    out = {}
    for sec in re.split(r"\n(?=### 移位)", path.read_text())[1:]:
        out[re.search(r"移位 = (\S+?)（", sec).group(1)] = sec
    return out


def bound_row(sec, m):
    """返回 (边际覆盖, 低ρ̂档, 有信息, AUGRC) 或 None。"""
    x = re.search(rf"^{re.escape(m)}\s+([\d.]+)\s+[\d.]+ \[[\d.,]+\]\s+([\d.]+|nan)\s+\S+\s+\S+\s+\S+\s+([\d.]+)\s+[\d.]+\s+([\d.]+)",
                  sec, re.M)
    return tuple(float(v) for v in x.groups()) if x else None


def sel_row(sec, m):
    x = re.search(rf"^{re.escape(m)}\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)", sec, re.M)
    return tuple(float(v) for v in x.groups()) if x else None


def rr(sec, key):
    return float(re.search(rf"{key} ([\d.]+)", sec).group(1))


def bounds_table(kinds, methods, src="bounds_{}_linear.txt", extra_rows=None):
    hdr = "| 移位 | 细胞系 | " + " | ".join(methods) + " |"
    lines = [hdr, "|" + "---|" * (len(methods) + 2)]
    for kind in kinds:
        for ds in DS:
            sec = sections(RV / src.format(ds))[kind]
            cells = []
            for m in methods:
                v = bound_row(sec, m)
                cells.append(f"{v[0]:.2f} / {v[1]:.2f}" if v else "—")
            lines.append(f"| {kind} | {NAME[ds]} | " + " | ".join(cells) + " |")
    return "\n".join(lines)


def main():
    b = {ds: sections(RV / f"bounds_{ds}_linear.txt") for ds in DS}
    print(r"\* X-Atlas/Orion（Xaira，另一实验室），跨细胞系先验 = 4 个 Weissman 筛选（跨实验室迁移）；"
          "批次匹配 + NTC 回归（k = 1）。固定阈值 r > 0.3 的选择（表 6 / 7）只在 Weissman 筛选上运行（X-Atlas r 中位 0.13）。\n")
    print("## 表 1：r(ρ̃, ρ̂)（测试集中位）\n")
    print("| 细胞系 | 移位 | 设计 | + 近邻 | + 跨细胞系 | 同左不用细胞数 |\n|---|---|---|---|---|---|")
    for ds in DS:
        for kind in ["random", "tilt_rho", "family"]:
            s = b[ds][kind]
            print(f"| {NAME[ds]} | {kind} | {rr(s, 'design'):.2f} | {rr(s, 'prior'):.2f} | {rr(s, 'xline'):.2f} | {rr(s, 'nocell'):.2f} |")
    print("\n## 表 2：误差上界，边际覆盖 / 低信度组覆盖\n")
    print(bounds_table(["random", "tilt_study", "family", "tilt_rho"],
                       ["SCP", "NCP-model", "NCP-prior", "NCP-nocell", "Mond-prior", "WCP-nocell", "Rob2-prior", "NCP-xline", "Oracle-Mond"]))
    print("\n## 表 3：half_depth\n")
    print(bounds_table(["half_depth"], ["SCP", "Mond-prior", "Rob2-prior", "DM-SCP", "DM-NCP-nocell", "DM-Mond-prior", "DM-Oracle-Mond"]))
    print("\n## 表 4：有信息比例 / AUGRC（random）\n")
    ms = ["SCP", "NCP-model", "NCP-nocell", "Mond-prior", "Rob2-prior", "NCP-xline", "Oracle-Mond"]
    print("| 细胞系 | " + " | ".join(ms) + " |\n|" + "---|" * (len(ms) + 1))
    for ds in DS:
        print(f"| {NAME[ds]} | " + " | ".join(f"{bound_row(b[ds]['random'], m)[2]:.2f} / {bound_row(b[ds]['random'], m)[3]:.3f}"
                                            for m in ms) + " |")
    print("\n## 表 5：倾斜强度曲线（tilt_rho:λ），边际覆盖 / 低信度组覆盖\n")
    ms = ["SCP", "NCP-nocell", "Mond-prior", "WCP-nocell", "Rob2-prior", "Rob3-nocell", "Oracle-Mond"]
    print("| 细胞系 | λ | r(ρ̃,ρ̂) | " + " | ".join(ms) + " |\n|" + "---|" * (len(ms) + 3))
    for ds in DS:
        t = sections(RV / f"tiltcurve_bounds_{ds}.txt")
        rows = [("0", b[ds]["random"])] + [(k.split(":")[1], v) for k, v in t.items()] + [("1.2", b[ds]["tilt_rho"])]
        for lam, sec in rows:
            print(f"| {NAME[ds]} | {lam} | {rr(sec, 'nocell'):.2f} | "
                  + " | ".join(f"{bound_row(sec, m)[0]:.2f} / {bound_row(sec, m)[1]:.2f}" for m in ms) + " |")
    for thr, tag, src, tsrc, dss in [("相对阈值 r > 训练池中位数", "6b", "select_rel_{}_linear.txt", "tiltcurve_select_rel_{}.txt", DS)]:
        print(f"\n## 表 {tag}：保形选择，FDR / 功效（{thr}，目标 FDR 0.2）\n")
        ms = ["model-conf", "prior-conf", "nocell-plugin", "nocell-conf", "nocell-wconf", "nocell-rob2", "nocell-dmconf", "xline-conf"]
        print("| 移位 | 细胞系 | " + " | ".join(ms) + " |\n|" + "---|" * (len(ms) + 2))
        for kind in ["random", "half_depth", "tilt_study", "family", "tilt_rho"]:
            for ds in dss:
                sec = sections(RV / src.format(ds))[kind]
                cells = []
                for m in ms:
                    v = sel_row(sec, m)
                    cells.append(f"{v[0]:.2f} / {v[2]:.2f}" if v else "—")
                print(f"| {kind} | {NAME[ds]} | " + " | ".join(cells) + " |")
        print(f"\n## 表 {tag.replace('6', '7')}：选择的倾斜强度曲线，FDR / 功效（{thr}）\n")
        ms = ["nocell-conf", "nocell-wconf", "nocell-rob2", "nocell-rob3"]
        print("| 细胞系 | λ | " + " | ".join(ms) + " |\n|" + "---|" * (len(ms) + 2))
        for ds in dss:
            t = sections(RV / tsrc.format(ds))
            s = sections(RV / src.format(ds))
            rows = [("0", s["random"])] + [(k.split(":")[1], v) for k, v in t.items()] + [("1.2", s["tilt_rho"])]
            for lam, sec in rows:
                print(f"| {NAME[ds]} | {lam} | " + " | ".join(f"{sel_row(sec, m)[0]:.2f} / {sel_row(sec, m)[2]:.2f}" for m in ms) + " |")
    # 只列已跑完的（文件里有 random 段）
    xs = [(f, t, src) for f, t, src in XSRC
          if (R / f"xsrc_bounds_{f}.txt").exists() and "random" in sections(R / f"xsrc_bounds_{f}.txt")]
    if xs:
        print("\n## 表 8：先验来源对照（random，30 次）：r(ρ̃, ρ̂) 与 NCP-xline 的低信度组覆盖 / 有信息比例 / AUGRC\n")
        print("| 目标 | 先验来源 | r(ρ̃,ρ̂) | 同左不用细胞数 | SCP 低信度组 | NCP-xline 低信度组 | 有信息 | AUGRC | 回顾参照 AUGRC |\n"
              "|---|---|---|---|---|---|---|---|---|")
        for f, t, src in xs:
            sec = sections(R / f"xsrc_bounds_{f}.txt")["random"]
            base = sections(R / f"bounds_{t}_linear.txt")["random"]
            v, o = bound_row(sec, "NCP-xline"), bound_row(sec, "Oracle-Mond")
            print(f"| {NAME[t]} | {src} | {rr(sec, 'xline'):.2f} | {rr(sec, 'nocell'):.2f} | {bound_row(sec, 'SCP')[1]:.2f} | "
                  f"{v[1]:.2f} | {v[2]:.2f} | {v[3]:.3f} | {o[3]:.3f} |")
            print(f"| {NAME[t]} | 默认（{'Weissman 其余 3 个' if t in WEISSMAN else 'Weissman 4 个'}） | {rr(base, 'xline'):.2f} | "
                  f"{rr(base, 'nocell'):.2f} | {bound_row(base, 'SCP')[1]:.2f} | {bound_row(base, 'NCP-xline')[1]:.2f} | "
                  f"{bound_row(base, 'NCP-xline')[2]:.2f} | {bound_row(base, 'NCP-xline')[3]:.3f} | {bound_row(base, 'Oracle-Mond')[3]:.3f} |")

if __name__ == "__main__":
    main()
