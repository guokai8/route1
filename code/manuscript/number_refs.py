"""
number_refs.py —— 把稿件中的 [ref: …] 占位换成按首次出现顺序的编号（Nat Comms：Introduction → Results → Discussion → Methods），
并生成参考文献表。每条引用用 doi / arXiv 号识别；完整条目在 FULL 中（均已人工核对，2026-11-27）。
运行：.venv/bin/python -I -B code/manuscript/number_refs.py
输出：results/manuscript/manuscript_numbered.md、results/manuscript/references.md
"""
import pathlib
import re

ROOT = pathlib.Path(__file__).resolve().parents[2]
M = ROOT / "results" / "manuscript"
ORDER = [("abstract_draft.md", "Abstract"), ("introduction_draft.md", "Introduction"), ("results_v3_draft.md", "Results"),
         ("discussion_draft.md", "Discussion"), ("methods_draft.md", "Methods")]

FULL = {
    "doi:10.1016/j.cell.2016.11.038": "Dixit, A. et al. Perturb-Seq: dissecting molecular circuits with scalable single-cell RNA profiling of pooled genetic screens. Cell 167, 1853–1866 (2016).",
    "doi:10.1016/j.cell.2016.11.048": "Adamson, B. et al. A multiplexed single-cell CRISPR screening platform enables systematic dissection of the unfolded protein response. Cell 167, 1867–1882 (2016).",
    "doi:10.1016/j.cell.2022.05.013": "Replogle, J. M. et al. Mapping information-rich genotype–phenotype landscapes with genome-scale Perturb-seq. Cell 185, 2559–2575.e28 (2022).",
    "doi:10.1038/s41588-025-02169-3": "Nadig, A. et al. Transcriptome-wide analysis of differential expression in perturbation atlases. Nat. Genet. (2025).",
    "doi:10.1101/2025.06.11.659105": "Xaira Therapeutics. X-Atlas/Orion: genome-wide Perturb-seq datasets via a scalable fix-cryopreserve platform for training dose-dependent biological foundation models. Preprint at bioRxiv (2025).",
    "doi:10.15252/msb.202211517": "Lotfollahi, M. et al. Predicting cellular responses to complex perturbations in high-throughput screens. Mol. Syst. Biol. 19, e11517 (2023).",
    "doi:10.1038/s41587-023-01905-6": "Roohani, Y., Huang, K. & Leskovec, J. Predicting transcriptional outcomes of novel multigene perturbations with GEARS. Nat. Biotechnol. 42, 927–935 (2024).",
    "doi:10.1038/s41592-024-02201-0": "Cui, H. et al. scGPT: toward building a foundation model for single-cell multi-omics using generative AI. Nat. Methods 21, 1470–1480 (2024).",
    "doi:10.1016/j.cell.2024.11.015": "Bunne, C. et al. How to build the virtual cell with artificial intelligence: priorities and opportunities. Cell 187, 7045–7063 (2024).",
    "doi:10.1038/s41592-025-02772-6": "Ahlmann-Eltze, C., Huber, W. & Anders, S. Deep-learning-based gene perturbation effect prediction does not yet outperform simple linear baselines. Nat. Methods 22, 1657–1661 (2025).",
    "doi:10.1038/s41587-025-02777-8": "Viñas Torné, R. et al. Systema: a framework for evaluating genetic perturbation response prediction beyond systematic variation. Nat. Biotechnol. (2025).",
    "doi:10.64898/2026.05.07.723486": "Nicol, P. B., Shivakumar, S. & Irizarry, R. A. Spurious correlation inflates performance in single-cell perturbation prediction. Preprint at bioRxiv (2026).",
    "doi:10.64898/2026.08.11.744177": "Wang, X., Kuipers, J., Hugi, F., Platt, R. J. & Beerenwinkel, N. Reliable single-cell perturbations explain and improve model performance. Preprint at bioRxiv (2026).",
    "arXiv:2611.05849": "Zhang, Z., Huang, Y., Feng, F. & Liu, J. A low-rank decoder bottleneck bounds reliability in foundation-model perturbation prediction. In Advances in Neural Information Processing Systems (2026); preprint at arXiv:2611.05849.",
    "doi:10.1126/science.aax4438": "Norman, T. M. et al. Exploring genetic interaction manifolds constructed from rich single-cell phenotypes. Science 365, 786–793 (2019).",
    "doi:10.64898/2026.10.12.758706": "Gallone, M., Ravidath, S. & Madireddy, S. Auditing confidence-calibrated benchmarking of single-cell perturbation models. Preprint at bioRxiv (2026).",
    "openreview:1uE9rtYYzp": "Alwani, A. & Wang, E. Y. ConfPert: distribution-free conformal coverage for single-cell perturbation predictors. ICML 2026 Workshop on Foundation Models for Life Sciences (2026). https://openreview.net/forum?id=1uE9rtYYzp",
    "doi:10.1126/science.aax6234": "Srivatsan, S. R. et al. Massively multiplex chemical transcriptomics at single-cell resolution. Science 367, 45–51 (2020).",
    "doi:10.1101/2025.02.20.639398": "Zhang, J. et al. Tahoe-100M: a giga-scale single-cell perturbation atlas for context-dependent gene function and cellular modeling. Preprint at bioRxiv (2025).",
    "arXiv:2611.01604": "Huang, X. Cell lines that share a well are not independent observations in the Tahoe-100M drug screen. Preprint at arXiv:2611.01604 (2026).",
    "doi:10.1080/01621459.2022.2060112": "Dunn, R., Wasserman, L. & Ramdas, A. Distribution-free prediction sets for two-layer hierarchical models. J. Am. Stat. Assoc. 118, 2491–2502 (2023).",
    "doi:10.64898/2026.02.18.706454": "Cole, E. et al. Foundation models improve perturbation response prediction. Preprint at bioRxiv (2026).",
    "arXiv:2510.07964": "Cheng, J., Chi, C., Zhou, J., Xin, H. & Xia, J. PRESCRIBE: predicting single-cell responses with Bayesian estimation. In Advances in Neural Information Processing Systems (2025); preprint at arXiv:2510.07964.",
    "arXiv:2107.07511": "Angelopoulos, A. N. & Bates, S. A gentle introduction to conformal prediction and distribution-free uncertainty quantification. Preprint at arXiv:2107.07511 (2021).",
    "arXiv:2210.01408": "Jin, Y. & Candès, E. J. Selection by prediction with conformal p-values. J. Mach. Learn. Res. 24(244), 1–41 (2023).",
    "arXiv:2407.01032": "Traub, J. et al. Overcoming common flaws in the evaluation of selective classification systems. In Advances in Neural Information Processing Systems (2024); preprint at arXiv:2407.01032.",
    "doi:10.1073/pnas.2214889120": "Jin, Y., Ren, Z. & Candès, E. J. Sensitivity analysis of individual treatment effects: a robust conformal inference approach. Proc. Natl Acad. Sci. USA 120, e2214889120 (2023).",
    "doi:10.1038/s41467-025-61165-7": "Xing, H. et al. Gaussian process modelling of single-cell perturbation data. Nat. Commun. 16, 5423 (2025).",
    "doi:10.1080/01621459.2017.1307116": "Lei, J., G'Sell, M., Rinaldo, A., Tibshirani, R. J. & Wasserman, L. Distribution-free predictive inference for regression. J. Am. Stat. Assoc. 113, 1094–1111 (2018).",
    "arXiv:2610.32962": "Huang, X. Shared clones make random cell halves look reproducible in pooled screens. Preprint at arXiv:2610.32962 (2026).",
    "doi:10.64898/2025.12.23.696273": "Zhu, R. et al. Genome-scale perturb-seq in primary human CD4+ T cells maps context-specific regulators of T cell programs and human immune traits. Cell (2026); preprint at bioRxiv.",
    "doi:10.1038/s41592-023-02144-y": "Peidli, S. et al. scPerturb: harmonized single-cell perturbation data. Nat. Methods 21, 531–540 (2024).",
    "arXiv:1905.03222": "Romano, Y., Patterson, E. & Candès, E. J. Conformalized quantile regression. In Advances in Neural Information Processing Systems 32 (2019).",
    "arXiv:1904.06019": "Tibshirani, R. J., Barber, R. F., Candès, E. J. & Ramdas, A. Conformal prediction under covariate shift. In Advances in Neural Information Processing Systems 32 (2019).",
    "doi:10.2307/1412159": "Spearman, C. The proof and measurement of association between two things. Am. J. Psychol. 15, 72–101 (1904).",
    "arXiv:2307.09291": "Jin, Y. & Candès, E. J. Model-free selective inference under covariate shift via weighted conformal p-values. Preprint at arXiv:2307.09291 (2023).",
}


def body(fname: str, label: str) -> str:
    t = (M / fname).read_text()
    b = t.split("\n---\n", 1)[1] if "\n---\n" in t else t
    b = b.split("\n## Terminology")[0].split("\n## 词数")[0]
    return re.sub(rf"^\s*## {label}\s*\n", "", b.strip()).rstrip("-\n ").strip()


def main():
    num, out = {}, []
    for f, lab in ORDER:
        text = body(f, lab)

        def repl(m):
            ids = []
            for one in m.group(1).split(";"):
                k = re.search(r"(doi:\S+|arXiv:\S+|openreview:\S+)", one).group(1).rstrip(".,")
                if k not in FULL:
                    raise KeyError(f"缺少完整条目：{k}")
                num.setdefault(k, len(num) + 1)
                ids.append(num[k])
            return "^" + ",".join(str(i) for i in sorted(ids)) + "^"

        out.append(f"## {lab}\n\n" + re.sub(r"\s?\[ref: ([^\]]+)\]", repl, text))
    refs = "\n".join(f"{n}. {FULL[k]} https://doi.org/{k[4:]}" if k.startswith("doi:") else f"{n}. {FULL[k]}"
                     for k, n in sorted(num.items(), key=lambda x: x[1]))
    (M / "references.md").write_text("## References\n\n" + refs + "\n")
    (M / "manuscript_numbered.md").write_text("\n\n".join(out) + "\n\n" + "## References\n\n" + refs + "\n")
    unused = set(FULL) - set(num)
    print(f"{len(num)} 篇引用已编号" + (f"；未使用：{unused}" if unused else ""))


if __name__ == "__main__":
    main()
