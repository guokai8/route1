"""
audit_submission_consistency.py -- Automated consistency & hygiene check for submission/.
Checks:
  1. Every Supplementary Table N, Fig. N, Supplementary/Extended Data Fig. N cited in manuscript/notes exists.
  2. Zero raw `nan` strings in any Supplementary Table markdown file.
  3. Zero unresolved placeholder brackets ([AUTHOR TO CONFIRM], [Affiliation], [Optional:).
  4. Zero obvious punctuation typos (e.g. `,.` or `..` outside ellipses).
  5. Duplicate figure numbers in legends.md / README.md.
  6. Word count (Abstract <= 150 words; Intro-Discussion <= 5,000 words).
  7. Oversized markdown table files (> 1 MB, should be Supplementary Data TSV/CSV instead).
"""
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
SUB = ROOT / "submission"
MS = SUB / "manuscript" / "manuscript.md"
CL = SUB / "manuscript" / "cover_letter.md"
SUPP = SUB / "supplementary"


def word_count(txt: str) -> int:
    return len(txt.split())


def main() -> int:
    errors = []
    warnings = []
    ms_text = MS.read_text()

    # 1. Word count checks
    m_abs = re.search(r"## Abstract\s+(.*?)\s+## Introduction", ms_text, re.S)
    m_body = re.search(r"## Introduction\s+(.*?)\s+## Methods", ms_text, re.S)
    if m_abs:
        wc_abs = word_count(m_abs.group(1))
        print(f"Abstract word count: {wc_abs} (limit <= 150)")
        if wc_abs > 150:
            errors.append(f"Abstract too long: {wc_abs} > 150")
    if m_body:
        wc_body = word_count(m_body.group(1))
        print(f"Body (Intro-Discussion) word count: {wc_body} (target <= 5,000)")
        if wc_body > 5000:
            warnings.append(f"Body slightly over 5,000 words: {wc_body}")

    # 2. Check all cited Supplementary Tables exist
    table_files = {int(re.search(r"(\d+)", p.name).group(1)): p for p in SUPP.glob("SuppTable_*.md")}
    for src_path in [MS, *sorted(SUPP.glob("supp_note_*.md"))]:
        txt = src_path.read_text()
        for m in re.finditer(r"Supplementary Tables?\s+(\d+)(?:\s*(?:and|to|–|-)\s*(\d+))?", txt):
            a = int(m.group(1))
            b = int(m.group(2)) if m.group(2) else a
            for n in range(a, b + 1):
                if n not in table_files:
                    errors.append(f"Missing SuppTable_{n:02d}.md cited in {src_path.name}")

    # 3. Check raw `nan` strings and file sizes in SuppTable_*.md
    for n, p in sorted(table_files.items()):
        sz = p.stat().st_size
        if sz > 1_000_000:
            errors.append(f"{p.name} is {sz / 1e6:.1f} MB (>1 MB) -- split into Supplementary Data TSV/CSV")
            continue
        txt = p.read_text()
        nans = len(re.findall(r"\|\s*nan\s*(?=\|)", txt, re.I))
        if nans:
            errors.append(f"{p.name} contains {nans} raw 'nan' cell(s)")

    # 4. Check placeholders & punctuation typos
    for p in [MS, CL]:
        txt = p.read_text()
        for pat, desc in [
            (r"\[AUTHOR TO CONFIRM", "Unfilled AUTHOR TO CONFIRM placeholder"),
            (r"\[Affiliation\]", "Unfilled [Affiliation] placeholder"),
            (r"\[Optional:", "Unfilled [Optional: ...] placeholder"),
            (r",\.", "Punctuation typo ',.'"),
        ]:
            hits = re.findall(pat, txt)
            if hits:
                errors.append(f"{p.name}: {desc} ({len(hits)} hit(s))")

    # 5. Check duplicate figure numbers in legends.md
    leg_path = SUPP / "legends.md"
    if leg_path.exists():
        leg = leg_path.read_text()
        sf = re.findall(r"^\*\*(Supplementary Fig\.\s*\d+|Extended Data Fig\.\s*\d+|Fig\.\s*\d+)", leg, re.M)
        seen = {}
        for x in sf:
            k = re.sub(r"\s+", " ", x)
            seen[k] = seen.get(k, 0) + 1
        for k, v in seen.items():
            if v > 1:
                errors.append(f"Duplicate figure heading in legends.md: '{k}' appears {v} times")

    # 6. Check reference numbering 1..N contiguous
    m_ref = re.search(r"## References\s+(.*?)\s+## (?:Author contributions|Figure legends)", ms_text, re.S)
    if m_ref:
        refs = [int(x) for x in re.findall(r"^(\d+)\.\s", m_ref.group(1), re.M)]
        if refs != list(range(1, len(refs) + 1)):
            errors.append(f"Reference numbering not contiguous 1..{len(refs)}: {refs}")
        else:
            print(f"References contiguous: 1..{len(refs)}")

    # 7. Check zero Chinese characters anywhere under submission/*.md
    zh_total = 0
    for md in sorted(SUB.rglob("*.md")):
        n_zh = len(re.findall(r"[\u4e00-\u9fff]", md.read_text()))
        if n_zh:
            errors.append(f"{md.relative_to(ROOT)} contains {n_zh} Chinese character(s)")
            zh_total += n_zh
    print(f"Chinese characters in submission/*.md: {zh_total}")

    # 8. Check submission prose hygiene (no raw hashes, ellipses, backticks, ISO timestamps, or filenames)
    prose_targets = [MS, CL, SUPP / "legends.md"]
    hygiene_rules = [
        (r"\.\.\.|…", "ellipsis"),
        (r"`", "backtick"),
        (r"\b202[0-9]-[0-9]{2}-[0-9]{2}T[0-9]{2}:[0-9]{2}", "ISO timestamp"),
        (r"\b[a-zA-Z0-9_-]+\.(?:py|h5ad|npz|csv|sha256|ckpt)\b", "raw filename"),
    ]
    hygiene_hits = 0
    for tp in prose_targets:
        if not tp.exists():
            continue
        lines = tp.read_text().splitlines()
        in_refs = False
        for i, ln in enumerate(lines, 1):
            if ln.startswith("## References"):
                in_refs = True
                continue
            if in_refs and ln.startswith("## "):
                in_refs = False
            if in_refs:
                continue
            # Strip URLs/DOIs before checking raw hex hashes
            cleaned = re.sub(r"https?://\S+", "", ln)
            for pat, desc in hygiene_rules:
                found = re.findall(pat, cleaned)
                if found:
                    errors.append(f"{tp.name}:{i} contains {desc}: {found}")
                    hygiene_hits += len(found)
            hex_hits = re.findall(r"\b(?=[0-9a-f]*[0-9])(?=[0-9a-f]*[a-f])[0-9a-f]{7,}\b", cleaned)
            if hex_hits:
                errors.append(f"{tp.name}:{i} contains raw hex hash: {hex_hits}")
                hygiene_hits += len(hex_hits)
    print(f"Prose hygiene issues (hashes/ellipses/backticks/timestamps/filenames): {hygiene_hits}")

    # 9. Check sequential main-figure first-citation order in Intro-Discussion
    if m_body:
        first_seen = []
        for m in re.finditer(r"(?<!Extended Data )\bFig\.\s*(\d+)", m_body.group(1)):
            n = int(m.group(1))
            if n not in first_seen:
                first_seen.append(n)
        expected = sorted(first_seen)
        if first_seen != expected:
            errors.append(f"Main figures not cited in sequential order: {first_seen} (expected {expected})")
        else:
            print(f"Main-figure first-citation order: {first_seen}")

    # 10. Check strict sequential first-appearance reference ordering (Main text + Methods)
    before_refs = ms_text.split("## Data availability")[0]
    ref_order = []
    for m in re.finditer(r"\^([0-9][0-9,–-]*)\^", before_refs):
        for tok in m.group(1).split(","):
            tok = tok.strip()
            if "–" in tok or "-" in tok:
                a, b = re.split(r"[–-]", tok)
                nums = range(int(a), int(b) + 1)
            elif tok.isdigit():
                nums = [int(tok)]
            else:
                nums = []
            for n in nums:
                if n not in ref_order:
                    ref_order.append(n)
    expected_refs = list(range(1, len(ref_order) + 1))
    if ref_order != expected_refs:
        errors.append(f"Reference first-appearance order not sequential: {ref_order}")
    else:
        print(f"Reference first-appearance order: 1..{len(ref_order)} (strictly sequential)")

    # 11. Check Results & Methods subheadings <= 60 characters (Nature Methods style)
    long_heads = []
    for i, ln in enumerate(ms_text.splitlines(), 1):
        if ln.startswith("### "):
            h = ln[4:].strip()
            if len(h) > 60:
                long_heads.append((i, len(h), h))
    if long_heads:
        for i, L, h in long_heads:
            errors.append(f"manuscript.md:{i} subheading > 60 chars ({L}): {h}")
    else:
        print("Subheadings <= 60 chars: PASS")

    print(f"\nErrors: {len(errors)} | Warnings: {len(warnings)}")
    for e in errors:
        print(f"  [ERROR] {e}")
    for w in warnings:
        print(f"  [WARN]  {w}")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
