#!/usr/bin/env python3
"""
Build Nature Methods-formatted review PDF (with 1.5x spacing, continuous line
numbers, hanging-indent References, and embedded full-page vector Figures 1-5 +
Extended Data Figures 1-5) and clean submission DOCX from ../manuscript.md.
"""
import pathlib
import re
import subprocess
import sys

BUILD_DIR = pathlib.Path(__file__).resolve().parent
MS_PATH = BUILD_DIR.parent / "manuscript.md"
DOCX_PATH = BUILD_DIR.parent / "manuscript.docx"
FIG_DIR = BUILD_DIR.parent.parent / "figures"
TEX_PATH = BUILD_DIR / "manuscript.tex"
TPL_PATH = BUILD_DIR / "tpl_final.tex"


def pandoc_md_to_tex(md_text: str) -> str:
    res = subprocess.run(
        ["pandoc", "-f", "markdown", "-t", "latex", "--shift-heading-level-by=-1"],
        input=md_text,
        text=True,
        capture_output=True,
        check=True,
    )
    return res.stdout


def extract_sections(md_text: str) -> dict[str, str]:
    """Split manuscript.md into ordered sections by top-level ## headings."""
    parts = re.split(r"\n(?=## )", md_text)
    sections: dict[str, str] = {}
    for part in parts[1:]:
        hdr_line, _, rest = part.partition("\n")
        key = hdr_line[3:].strip()
        sections[key] = rest.strip()
    return sections


def parse_figure_entries(blk: str) -> list[tuple[str, str]]:
    """Return list of (short_key_filename, markdown_entry) from legend block."""
    entries = []
    for chunk in re.split(r"\n\n(?=\*\*(?:Extended Data )?Fig\.)", blk.strip()):
        chunk = chunk.strip()
        if not chunk:
            continue
        m_ed = re.match(r"\*\*Extended Data Fig\.\s*(\d+)", chunk)
        m_main = re.match(r"\*\*Fig\.\s*(\d+)", chunk)
        if m_ed:
            entries.append((f"EDFig{m_ed.group(1)}.pdf", chunk))
        elif m_main:
            entries.append((f"Fig{m_main.group(1)}.pdf", chunk))
    return entries


def build_ref_latex(refs_md: str) -> str:
    items = []
    for ln in refs_md.splitlines():
        ln = ln.strip()
        if not ln:
            continue
        m = re.match(r"^(\d+)\.\s+(.*)$", ln)
        if not m:
            continue
        num, body = m.group(1), m.group(2)
        tex_body = pandoc_md_to_tex(body).strip()
        items.append(f"\\noindent\\hangindent=2em\\hangafter=1\\makebox[2em][l]{{{num}.}}{tex_body}\\par\\vspace{{2.5pt}}")
    return (
        "\\clearpage\n"
        "\\singlespacing\n"
        "\\section{References}\n"
        "{\\raggedright\\fontsize{9.5}{12}\\selectfont\n"
        + "\n".join(items)
        + "\n}\n"
    )


def build_figure_plate(pdf_name: str, caption_md: str, label_prefix: str) -> str:
    pdf_rel = f"../../figures/{pdf_name}"
    if not (FIG_DIR / pdf_name).exists():
        raise FileNotFoundError(f"Missing vector figure: {FIG_DIR / pdf_name}")
    cap_tex = pandoc_md_to_tex(caption_md).strip()
    # Dynamically size figure height so even very long captions fit cleanly on 1 page
    n_chars = len(caption_md)
    if n_chars > 1700:
        max_h = "0.52\\textheight"
        font_sz = "\\fontsize{8.2}{10.2}\\selectfont"
    elif n_chars > 1100:
        max_h = "0.59\\textheight"
        font_sz = "\\fontsize{8.8}{11}\\selectfont"
    else:
        max_h = "0.66\\textheight"
        font_sz = "\\fontsize{9.2}{11.5}\\selectfont"
    heading = f"\\noindent{{\\fontsize{{10}}{{12}}\\selectfont\\bfseries\\color{{nmnavy}}{label_prefix}}}\\par\\vspace{{8pt}}\n"
    return (
        "\\clearpage\n"
        "\\nolinenumbers\n"
        "\\singlespacing\n"
        + heading
        + "\\begin{center}\n"
        + f"\\includegraphics[width=\\textwidth,height={max_h},keepaspectratio]{{{pdf_rel}}}\n"
        + "\\end{center}\n"
        + "\\vspace{8pt}\n"
        + f"{{\\noindent{font_sz}{cap_tex}\\par}}\n"
    )


def build_pdf_body(ms_text: str) -> str:
    secs = extract_sections(ms_text)
    chunks = []

    # Abstract (single-spaced slightly tighter block, crisp Nature Methods style)
    abs_tex = pandoc_md_to_tex(secs["Abstract"]).strip()
    chunks.append(
        "\\noindent{\\fontsize{10}{12}\\selectfont\\bfseries Abstract}\\par\\vspace{4pt}\n"
        "{\\noindent\\fontsize{10.5}{14.5}\\selectfont\\onehalfspacing " + abs_tex + "\\par}\n"
        "\\nolinenumbers\\vspace{10pt}\n\\noindent\\rule{\\textwidth}{0.4pt}\\vspace{6pt}\\linenumbers\n"
    )

    # Introduction (NO literal "Introduction" heading — true Nature Methods style!)
    intro_tex = pandoc_md_to_tex(secs["Introduction"]).strip()
    chunks.append("\\noindent " + intro_tex + "\n")

    # Results & Discussion
    for key in ("Results", "Discussion"):
        chunks.append(f"\n\\section{{{key}}}\n" + pandoc_md_to_tex(secs[key]).strip() + "\n")

    # Methods (starts on a new page, matching Nature Methods review layout)
    chunks.append("\n\\clearpage\n\\section{Methods}\n" + pandoc_md_to_tex(secs["Methods"]).strip() + "\n")

    # Data & Code availability right after Methods
    for key in ("Data availability", "Code availability"):
        chunks.append(f"\n\\section{{{key}}}\n" + pandoc_md_to_tex(secs[key]).strip() + "\n")

    # References (new page, single-spaced, hanging indent)
    chunks.append("\n" + build_ref_latex(secs["References"]))

    # Author contributions & Competing interests
    chunks.append("\n\\vspace{10pt}\n\\onehalfspacing\n")
    for key in ("Author contributions", "Competing interests"):
        chunks.append(f"\\section{{{key}}}\n" + pandoc_md_to_tex(secs[key]).strip() + "\n")

    # Embedded full-page Main Figures 1-5
    for fname, cap in parse_figure_entries(secs["Figure legends"]):
        fig_num = re.search(r"\d+", fname).group(0)
        chunks.append(build_figure_plate(fname, cap, f"MAIN FIGURE {fig_num}"))

    # Embedded full-page Extended Data Figures 1-5
    for fname, cap in parse_figure_entries(secs["Extended Data Figure legends"]):
        fig_num = re.search(r"\d+", fname).group(0)
        chunks.append(build_figure_plate(fname, cap, f"EXTENDED DATA FIGURE {fig_num}"))

    return "\n".join(chunks)


def build_docx(ms_text: str) -> None:
    """Build clean Nature Methods DOCX (omitting literal '## Introduction' heading)."""
    docx_md = re.sub(r"\n## Introduction\n\n", "\n\n", ms_text, count=1)
    subprocess.run(
        ["pandoc", "-f", "markdown", "-t", "docx", "-o", str(DOCX_PATH)],
        input=docx_md,
        text=True,
        check=True,
    )
    print(f"Wrote {DOCX_PATH} ({DOCX_PATH.stat().st_size / 1024:.1f} KB)")


def main() -> None:
    ms_text = MS_PATH.read_text()
    build_docx(ms_text)

    body_tex = build_pdf_body(ms_text)
    tpl_tex = TPL_PATH.read_text()
    assert "$body$" in tpl_tex
    full_tex = tpl_tex.replace("$body$", body_tex)
    TEX_PATH.write_text(full_tex)
    print(f"Wrote {TEX_PATH} ({TEX_PATH.stat().st_size / 1024:.1f} KB)")

    # Compile with tectonic (run inside BUILD_DIR so relative ../../figures paths resolve)
    r = subprocess.run(
        ["tectonic", "--print", TEX_PATH.name],
        cwd=str(BUILD_DIR),
        capture_output=True,
        text=True,
    )
    if r.returncode != 0:
        print(r.stderr[-3000:], file=sys.stderr)
        sys.exit(r.returncode)
    missing = [ln for ln in (r.stdout + "\n" + r.stderr).splitlines() if "Missing character" in ln]
    if missing:
        print("MISSING CHARACTERS DETECTED:", file=sys.stderr)
        for ln in missing[:20]:
            print("  " + ln, file=sys.stderr)
        sys.exit(2)
    pdf_path = BUILD_DIR / "manuscript.pdf"
    print(f"Wrote {pdf_path} ({pdf_path.stat().st_size / 1024:.1f} KB) | ZERO_MISSING_CHARS")


if __name__ == "__main__":
    main()
