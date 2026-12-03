"""GPB port of the paper-figure printed-size gate.

Reuses the reference implementation rather than rewriting it; three things are project-specific
and are the only things this file changes: the column width, the point floor, and the fact that
GPB wants uppercase panel letters (the upstream helper lowercases them, so it is not used here).

Every figure script does:

    from pub_style import COLUMN, gpb_rc, save_pub
    gpb_rc()
    # COLUMN is the full column width IN INCHES (5.77 in = 146.6 mm), so a full-width figure is
    # figsize=(COLUMN, h) with h in inches. Multiplying COLUMN by a number makes it that many
    # columns wide, which is what the upstream helper is for, not this one.
    fig = plt.figure(figsize=(COLUMN, COLUMN * 0.9))     # author AT the column width
    ...
    save_pub(fig, "06_Bioinformatics_Submission/figures/Figure3_iedb_benchmark")

save_pub writes the PDF/SVG, then reads the PDF back and RAISES if anything prints below the
floor, if the canvas is not the width requested, if text present in the SVG vanished from the
PDF, or if a legend/annotation prints over the data. A report gets ignored under deadline;
an exception does not.
"""
import pathlib
import sys

_SKILL = pathlib.Path(r"C:/Users/woodh/.claude/skills/paper-figure/scripts/printed_gate")
if str(_SKILL) not in sys.path:
    sys.path.insert(0, str(_SKILL))

import matplotlib  # noqa: E402
import fig_style as _fs  # noqa: E402  (needs the skill dir on sys.path)

# GPB publishes no numeric column width. 146.6 mm is derived from GPB's own RTF manuscript
# template: paperw 11906 twips minus margl/margr 1797 twips each = 8312 twips = 146.6 mm.
# Single measurement — the typeset-article PDF could not be fetched to cross-check (OUP and PMC
# both block non-browser downloads), so this is the conservative value: if the real column is
# wider, placed type only gets larger.
COLUMN_MM = 146.6
COLUMN = COLUMN_MM / 25.4          # inches; use COLUMN * n for figsize
MM = 1 / 25.4

# GPB asks only for legible type. 5 pt is the hard floor the gate was built around; 6 pt is what
# this package is held to, because every figure here is line art a reviewer reads at print size.
MIN_FONT = 6.0


def gpb_rc():
    """Canvas and export settings that make authored pt == printed pt.

    Deliberately does NOT restyle fonts: each script's own rcParams block is already tuned and
    adopting the upstream typography would re-lay-out every panel for no scientific gain.
    """
    matplotlib.rcParams.update({
        # bbox_inches="tight" is the root cause of the unknown per-figure placement scale
        "savefig.bbox": None,
        "savefig.pad_inches": 0.0,
        "figure.constrained_layout.use": True,   # resolves at canvas.draw(), so measure after
        "pdf.fonttype": 42,                      # embedded TrueType, editable
        "svg.fonttype": "none",                  # live text in SVG (also the dropped-text probe)
        "savefig.dpi": 700,                      # embedded rasters clear GPB's 600 dpi line art
        "font.monospace": ["Consolas", "Courier New"],  # peptide sequences; not DejaVu Sans Mono
        # No mathtext.fontset override: none of these figures use $...$, and if one starts to,
        # matplotlib's default 'dejavusans' will put a DejaVu family in the PDF and
        # audit_gpb_figures.py fails the figure on the font check. That is the guard.
    })


def save_pub(fig, stem, panels=None, strict=True, **kw):
    """Write PDF + SVG at the authored canvas and refuse the figure if it fails the gate."""
    return _fs.save_pub(fig, stem, formats=kw.pop("formats", ("pdf", "svg")),
                        target_mm=COLUMN_MM, floor=MIN_FONT, width_tol=2.0,
                        panels=panels, strict=strict, **kw)
