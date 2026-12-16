#!/usr/bin/env python3
"""Build gpb_submission/supplementary_figures.pdf from the manuscript + current figure PDFs.

Reads the Figure S1–S4 legends straight out of manuscript_plos_numbered.md, so the supplementary
PDF cannot drift from the manuscript the way the hand-assembled copy did (it was stale by one
figure rebuild on 2026-11-26). One figure per page, caption + 'Alt text:' under it, per GPB.

Usage: python scripts/build_supplementary_figures.py
"""
import re, subprocess, sys, tempfile, pathlib
import pymupdf

ROOT = pathlib.Path(__file__).resolve().parents[1]
MS = ROOT / "06_Bioinformatics_Submission/manuscript_plos_numbered.md"
FIGS = ROOT / "06_Bioinformatics_Submission/figures"
OUT = ROOT / "gpb_submission/supplementary_figures.pdf"

text = MS.read_text(encoding="utf-8")
title = re.search(r"^# (.+)$", text, re.M).group(1)

# each legend block: **Figure S1.** ... [blank line] [Alt text: ...]
blocks = re.findall(r"^\*\*(Figure S\d+\.)\*\*(.+?)(?=\n\n\*\*Figure |\n## |\Z)", text, re.S | re.M)
assert blocks, "no Figure S legends found in the manuscript"
n_figfiles = len(list(FIGS.glob("FigureS*_*.pdf")))
assert len(blocks) == n_figfiles, (
    f"supplementary legends ({len(blocks)}) != FigureS PDFs on disk ({n_figfiles}): "
    f"{[b[0] for b in blocks]}"
)

pages = []
for head, body in blocks:
    sid = head.split()[1].rstrip(".")           # S1
    alt = re.search(r"Alt text:(.+?)(?=\n\n|\Z)", body, re.S)
    # the Alt text paragraph is part of the captured block; cut it out of the caption so it
    # is emitted once, not twice
    cap = " ".join(body[: alt.start()].split()) if alt else " ".join(body.split())
    assert cap, f"empty caption for {head}"
    img = next(iter(FIGS.glob(f"Figure{sid}_*.pdf")), None)
    assert img, f"no PDF matching Figure{sid}_*.pdf in {FIGS}"
    # Fit strictly inside 170 x 168 mm while passing ONLY width=... so LaTeX preserves exact 1:1 aspect ratio
    doc = pymupdf.open(str(img))
    r = doc[0].rect
    doc.close()
    w_mm, h_mm = r.width * 25.4 / 72.0, r.height * 25.4 / 72.0
    fit_w = w_mm * min(170.0 / w_mm, 168.0 / h_mm)
    pages.append(f"![]({img.as_posix()}){{width={fit_w:.1f}mm}}\n\n"
                 f"**{head}** {cap}\n\nAlt text: {alt.group(1).strip() if alt else 'MISSING'}\n\n\\newpage\n")

md = f"# {title}\n\n## Supplementary Figures\n\n\\newpage\n\n" + "\n\n".join(pages)

with tempfile.TemporaryDirectory() as td:
    src = pathlib.Path(td) / "supp.md"
    src.write_text(md, encoding="utf-8")
    subprocess.run(["pandoc", str(src), "-o", str(OUT), "--pdf-engine=xelatex",
                    "-V", "geometry:margin=1.5cm", "-V", "fontsize=10pt",
                    "-V", "mainfont=Cambria", "-V", "monofont=DejaVu Sans Mono", "--resource-path", str(ROOT)], check=True)

print(f"wrote {OUT} with {len(pages)} figures")
