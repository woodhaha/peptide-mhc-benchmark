#!/usr/bin/env python3
"""Convert author-year citations to PLOS numbered [n] citations, order of appearance.

Operates on manuscript_bioinformatics_v2.md. Prints the mapping and writes the
converted manuscript to a NEW file (does not overwrite the source).
"""
import re, sys

SRC = "06_Bioinformatics_Submission/manuscript_bioinformatics_v2.md"
DST = "06_Bioinformatics_Submission/manuscript_plos_numbered.md"

# (surname, year, second-author-surname-or-None) in reference-list order
REFS = [
    ("Albert", 2023, None), ("Backert", 2015, "Kohlbacher"), ("Bernett", 2024, None),
    ("Carri", 2023, None), ("Cheng", 2025, None), ("Collins", 2024, None), ("Falk", 1991, None),
    ("Fasoulis", 2024, None), ("Harndahl", 2012, None), ("Henikoff", 1992, "Henikoff"),
    ("Hermann", 2024, None), ("Jappe", 2020, None), ("Kapoor", 2023, "Narayanan"),
    ("Li", 2026, None), ("Lin", 2023, None), ("Lundegaard", 2010, None), ("Malekzadeh", 2020, None),
    ("Mares", 2025, None), ("Mitlehner", 2026, None), ("Munim", 2026, None), ("Nielsen", 2003, None), ("Nilsson", 2025, None), ("Northcutt", 2021, None), ("O'Donnell", 2020, None),
    ("Paul", 2020, None), ("Peters", 2018, None), ("Preibisch", 2026, None), ("Quandt", 2018, None), ("Rammensee", 1995, None),
    ("Reynisson", 2020, None), ("Rives", 2021, None), ("Ruppert", 1993, None),
    ("Sanz-Guerrero", 2026, "von der Wense"), ("Sasse", 2025, None), ("Schuh", 2026, None),
    ("Shapiro", 2026, "Bassani-Sternberg"), ("Tadros", 2025, None), ("Villanueva-Flores", 2025, None), ("Vo", 2025, None), ("Wang", 2026, None), ("Wohlwend", 2025, None),
    ("Xu", 2026, None), ("Zhang", 2026, None), ("Zhao", 2018, "Sher"),
]

def cit_re(surname, year, second):
    pat = re.escape(surname)
    if second:
        pat += r" and " + re.escape(second)
    else:
        pat += r" et al\."
    pat += r", " + str(year)
    return re.compile(pat)

CITS = [(i, cit_re(s, y, s2)) for i, (s, y, s2) in enumerate(REFS)]

text = open(SRC, encoding="utf-8").read()
body, after_refs = text.split("## References", 1)
# Split refs_block from any trailing sections (e.g. ## Figure legends, ## Tables)
m_tail = re.search(r"\n(## (?:Figure legends|Tables)\b.*)", after_refs, re.S)
if m_tail:
    refs_block = after_refs[:m_tail.start()]
    tail = "\n" + m_tail.group(1)
else:
    refs_block = after_refs
    tail = ""

order = []  # ref indices in order of first appearance

def process_group(inner):
    parts = [p.strip() for p in inner.split(";")]
    nums = []
    for p in parts:
        hit = None
        for ref_idx, rgx in CITS:
            if rgx.fullmatch(p):
                hit = ref_idx
                break
        if hit is None:
            return None  # not a pure-citation group
        if hit not in order:
            order.append(hit)
        nums.append(hit)
    nummap = {r: i + 1 for i, r in enumerate(order)}
    vals = [nummap[r] for r in nums]
    # AMA-11th: collapse >=3 consecutive reference numbers into en-dash ranges (e.g. [30–32])
    out_parts = []
    i = 0
    while i < len(vals):
        j = i
        while j + 1 < len(vals) and vals[j + 1] == vals[j] + 1:
            j += 1
        if j - i >= 2:
            out_parts.append(f"{vals[i]}–{vals[j]}")
        else:
            for k in range(i, j + 1):
                out_parts.append(str(vals[k]))
        i = j + 1
    return "[" + ",".join(out_parts) + "]"

def repl(m):
    res = process_group(m.group(1))
    if res is None:
        return m.group(0)  # keep original parens for non-citations
    return res  # "[n1,n2]"

body2 = re.sub(r"\(([^()]*)\)", repl, body)
tail2 = re.sub(r"\(([^()]*)\)", repl, tail) if tail else ""

# reorder references: split the refs block into individual entries
ref_entries = [l for l in refs_block.strip().split("\n") if l.strip() and l.strip() != "## References" and not l.strip().startswith("---")]
assert len(ref_entries) == len(REFS), f"expected {len(REFS)} refs, got {len(ref_entries)}"

reordered = [ref_entries[i] for i in order]
numbered = [f"{n}. {r}" for n, r in enumerate(reordered, 1)]

out = body2 + "## References\n\n" + "\n".join(numbered) + "\n" + tail2

open(DST, "w", encoding="utf-8").write(out)

# report
print("=== citation -> number mapping (order of appearance) ===")
for n, i in enumerate(order, 1):
    s, y, s2 = REFS[i]
    print(f"  [{n}] {s}{' and '+s2 if s2 else ' et al.'}, {y}")
print(f"\nTotal unique refs cited: {len(order)} / {len(REFS)}")
uncited = [i for i in range(len(REFS)) if i not in order]
print(f"Uncited refs: {uncited}")
print(f"Wrote {DST}")
