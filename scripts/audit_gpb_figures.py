#!/usr/bin/env python3
"""GPB figure audit: printed-size / font / raster / panel-letter gate.

The submitted artifacts are EPS; the masters are PDF in 06_Bioinformatics_Submission/figures.
Both are 1:1 in PostScript points (gs eps2write -dEPSCrop), which this script asserts.

Printed size = authored pt * (COLUMN_MM / authored canvas width in mm).
Anything reported without that multiplication is decoration.

GPB (Genomics Proteomics Bioinformatics, OUP) rules verified live 2026-11-26:
  formats .jpeg/.jpg/.tiff/.eps only (.pdf rejected);
  panels labelled A, B, C, D in the upper-left corner of each panel;
  raster >=350 dpi (pictures), >=600 dpi (line art), 1200 dpi fine line art;
  vector images carry no resolution requirement;
  alt text required per figure, in the manuscript under the caption.
"""
import json, re, sys, pathlib
import pymupdf

ROOT = pathlib.Path(__file__).resolve().parents[1]
EPS = ROOT / "gpb_submission/figures"
PDF = ROOT / "06_Bioinformatics_Submission/figures"

# GPB publishes no numeric column width. Override with the measured value:
#   --column <mm>   e.g. measured from a compiled GPB article PDF
COLUMN_MM = float(sys.argv[sys.argv.index("--column") + 1]) if "--column" in sys.argv else 178.0
MIN_PT = 5.0        # hard floor
WARN_PT = 6.0       # below this is risky for an OUP journal
RPI_LINEART = 600   # embedded raster in a chart = line art, not a photograph
RPI_PHOTO = 350
PT2MM = 25.4 / 72.0

# GPB's published instructions require editable, embedded text and give no font-family rule
# (verified live 2026-11-26), so the bar is: a real installed/embedded family, no silent
# matplotlib fallback. Consolas is the deliberate monospace for peptide residue alignment;
# DejaVu* is what fires when a family is missing, so DejaVu stays a FAIL.
ALLOWED = re.compile(r"arial|helvet|nimbus|liberation|consolas|courier", re.I)


def eps_bbox(p: pathlib.Path):
    for line in p.open("rb").read().split(b"\n"):
        if line.startswith(b"%%BoundingBox"):
            v = [float(x) for x in line.split()[1:5]]
            return (v[2] - v[0], v[3] - v[1])
    raise AssertionError(f"no %%BoundingBox in {p.name}")


def printed_pt(size, authored_w_mm):
    return size * (COLUMN_MM / authored_w_mm)


def audit(pdf_path: pathlib.Path):
    doc = pymupdf.open(pdf_path)
    page = doc[0]
    w_pt, h_pt = page.rect.width, page.rect.height
    authored_mm = w_pt * PT2MM
    scale = COLUMN_MM / authored_mm

    spans, fonts, rasters = [], set(), []
    for blk in page.get_text("dict")["blocks"]:
        for ln in blk.get("lines", []):
            for sp in ln["spans"]:
                if not sp["text"].strip():
                    continue
                spans.append({"t": sp["text"], "sz": round(sp["size"], 2),
                              "font": sp["font"], "dir": ln["dir"],
                              "bbox": [round(v, 1) for v in sp["bbox"]]})
                fonts.add(sp["font"])
    for img in page.get_images(full=True):
        xref = img[0]
        rects = page.get_image_rects(xref)
        if not rects:
            continue
        r = rects[0]
        w_in, h_in = r.width / 72.0, r.height / 72.0
        if w_in > 0 and h_in > 0:
            rasters.append({"xref": xref, "px": [img[2], img[3]],
                            "w_mm": round(r.width * PT2MM, 1), "h_mm": round(r.height * PT2MM, 1),
                            "x_ppi": round(img[2] / w_in, 1), "y_ppi": round(img[3] / h_in, 1)})
    doc.close()

    # panel letters: standalone A-H / a-h rendered as text
    uppers = sorted({s["t"].strip() for s in spans if re.fullmatch(r"[A-H]", s["t"].strip())})
    lowers = sorted({s["t"].strip() for s in spans if re.fullmatch(r"[a-h]", s["t"].strip())})

    fails, warns = [], []
    sizes = sorted({s["sz"] for s in spans})
    if sizes:
        small = [(s, printed_pt(s, authored_mm)) for s in sizes if printed_pt(s, authored_mm) < MIN_PT]
        if small:
            fails.append("printed type below %.1f pt: %s" % (MIN_PT,
                         ", ".join(f"{a}pt->{b:.2f}pt" for a, b in small)))
        elif min(printed_pt(s, authored_mm) for s in sizes) < WARN_PT:
            warns.append("printed type under %.1f pt: min %.2f pt" % (WARN_PT,
                         min(printed_pt(s, authored_mm) for s in sizes)))
    bad = sorted(f for f in fonts if not ALLOWED.search(f))
    if bad:
        fails.append(f"non-Arial/Helvetica font: {', '.join(bad)}")
    for r in rasters:
        ppi = min(r["x_ppi"], r["y_ppi"])
        if ppi * scale < RPI_LINEART:
            warns.append(f"embedded raster {r['px']} at {ppi:.0f} ppi "
                         f"({r['w_mm']}x{r['h_mm']} mm) -> {ppi*scale:.0f} ppi printed; "
                         f"GPB wants {RPI_LINEART} for line art")
    SINGLE_PANEL_FILES = {"FigureS4_ms_eluted_recognition.pdf"}
    if lowers:
        fails.append(f"panel letters lowercase {lowers}; GPB requires uppercase A/B/C/D")
    if not uppers and not lowers and pdf_path.name not in SINGLE_PANEL_FILES:
        fails.append("no panel letters drawn at all")

    # Off-canvas text. A title or legend wider than its column is cropped by the publisher, and
    # cairo_pdf drops it silently, so no font-size or panel-letter check ever sees this class.
    # Six real instances (Fig1 A/C titles colliding, Fig1 B/D + Fig6 B titles clipped, Fig1 C/D and
    # Fig6 B value labels cut) were reported by eye on 2026-11-26, none by the checks above.
    outside = [s for s in spans if s["bbox"][2] > w_pt - 0.6 or s["bbox"][0] < 0.6
               or s["bbox"][3] > h_pt - 0.6 or s["bbox"][1] < 0.6]
    if outside:
        fails.append("text drawn outside the canvas, will be cropped: "
                     + ", ".join(repr(s["t"][:26]) for s in outside[:5]))

    # Cross-check against the SVG master: off-canvas text survives into SVG but is dropped from
    # the PDF, so a PDF with far fewer text items than its own SVG lost something.
    svg = pdf_path.with_suffix(".svg")
    if svg.exists():
        n_svg = svg.read_text(encoding="utf-8", errors="ignore").count("<text")
        if n_svg and len(spans) < 0.5 * n_svg:
            fails.append(f"PDF carries {len(spans)} text items vs {n_svg} in the SVG master "
                         f"(< 50%): text present in the drawing was dropped from the PDF")

    return {"file": pdf_path.name, "w_mm": round(authored_mm, 1), "h_mm": round(h_pt * PT2MM, 1),
            "scale": round(scale, 3), "pt_sizes": sizes,
            "min_printed_pt": round(min(printed_pt(s, authored_mm) for s in sizes), 2) if sizes else None,
            "fonts": sorted(fonts), "panels_upper": uppers, "panels_lower": lowers,
            "rasters": rasters, "n_spans": len(spans), "fails": fails, "warns": warns}


def main():
    assert (COLUMN_MM > 0), "COLUMN_MM must be the measured journal column width"
    assert abs(printed_pt(6.0, 183.0) - 6.0 * COLUMN_MM / 183.0) < 1e-9, "scale math"
    # the EPS/PDF geometry agreement check; also asserts the row count we expect
    eps = sorted(EPS.glob("*.eps"))
    assert len(eps) == 10, f"expected 10 submitted EPS, found {len(eps)}"
    rows = []
    for e in eps:
        pdf = PDF / (e.stem + ".pdf")
        assert pdf.exists(), f"missing master PDF for {e.name}"
        ew, eh = eps_bbox(e)
        doc = pymupdf.open(pdf)
        pw, ph = doc[0].rect.width, doc[0].rect.height
        doc.close()
        assert abs(ew - pw) <= 1 and abs(eh - ph) <= 1, \
            f"{e.name}: EPS bbox {ew:.0f}x{eh:.0f} != PDF {pw:.0f}x{ph:.0f} pt"
        rows.append(audit(pdf))

    print(f"COLUMN_MM={COLUMN_MM}  (printed pt = authored pt x column/authored width)\n")
    hdr = f"{'figure':34} {'mm':>10} {'scale':>6} {'min_pt':>7} {'panels':>9} {'spans':>6}"
    print(hdr); print("-" * len(hdr))
    nf = nw = 0
    for r in rows:
        pan = "".join(r["panels_upper"]) or "".join(r["panels_lower"]).upper() + "(lc)"
        print(f"{r['file'][:34]:34} {r['w_mm']:>5}x{r['h_mm']:<4} {r['scale']:>6} "
              f"{str(r['min_printed_pt']):>7} {pan:>9} {r['n_spans']:>6}")
        for f in r["fails"]:
            print(f"    FAIL {f}"); nf += 1
        for w in r["warns"]:
            print(f"    warn {w}"); nw += 1
    print(f"\n{len(rows)} figures | {nf} FAIL | {nw} warn")
    out = ROOT / "06_Logs/gpb_figure_audit.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps({"column_mm": COLUMN_MM, "min_pt": MIN_PT,
                               "warn_pt": WARN_PT, "figures": rows}, indent=2), encoding="utf-8")
    print(f"wrote {out}")
    return 1 if nf else 0


if __name__ == "__main__":
    sys.exit(main())
