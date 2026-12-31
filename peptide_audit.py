#!/usr/bin/env python3
"""Standalone peptide-MHC benchmark-hygiene CLI & manuscript consistency auditor.

Implements the four empirical benchmark-hygiene checks from Table 3 — zero external
private dependencies — plus a self-contained config-driven manuscript consistency
checker (`check`, default when run with no subcommand).

Subcommands:
  cutpoint       Audit cross-predictor rank correlation, balanced/prior-reweighted
                 hard-label agreement, Cohen's kappa, prior-reweighted PPV, and
                 cutpoint alignment (supports lower-is-better ranks or --higher-is-better).
  null           Test whether a random-label control falls within binomial 95% CI
                 of chance (1/K), flagging degenerate-null artifacts.
  snapshot       Record SHA-256 checksums and runtime package versions for data
                 snapshots and model checkpoints.
  check          Run config-driven tripwire, reference, and figure-inventory checks
                 against `audit_config.json` (default if no subcommand is given).
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.metadata
import json
import platform
import re
import sys
from pathlib import Path

import numpy as np
from scipy.stats import binomtest, spearmanr


# ---------------------------------------------------------------------------
# Table 3 empirical benchmark-hygiene checks
# ---------------------------------------------------------------------------
def cmd_cutpoint(args: argparse.Namespace) -> int:
    rows = list(csv.DictReader(Path(args.csv).open(encoding="utf-8-sig")))
    a = np.array([float(r[args.col_a]) for r in rows], dtype=float)
    b = np.array([float(r[args.col_b]) for r in rows], dtype=float)
    rho, pval = spearmanr(a, b)
    higher = bool(args.higher_is_better)

    def classify_3(x):
        if higher:
            return np.where(x >= args.sb_cut, 2, np.where(x >= args.wb_cut, 1, 0))
        return np.where(x < args.sb_cut, 2, np.where(x < args.wb_cut, 1, 0))

    c_a, c_b = classify_3(a), classify_3(b)
    agree_3 = float((c_a == c_b).mean())
    n = len(a)
    pe = sum(((c_a == k).sum() / n) * ((c_b == k).sum() / n) for k in (0, 1, 2))
    kappa = (agree_3 - pe) / (1.0 - pe) if pe < 1.0 else 1.0

    bin_a = (a >= args.wb_cut).astype(int) if higher else (a < args.wb_cut).astype(int)
    bin_b = (b >= args.wb_cut).astype(int) if higher else (b < args.wb_cut).astype(int)
    agree_bin = float((bin_a == bin_b).mean())

    # Sweep predictor B's threshold to find best alignment to predictor A's wb_cut
    if higher:
        grid = np.linspace(float(np.min(b)), float(np.max(b)), 201)
    else:
        grid = np.concatenate([np.linspace(0.5, 25.0, 246), np.linspace(26.0, 50.0, 25)])
    best_thr, best_agree = args.wb_cut, agree_bin
    for thr in grid:
        pred_b = (b >= thr).astype(int) if higher else (b < thr).astype(int)
        ag = float((bin_a == pred_b).mean())
        if ag > best_agree:
            best_agree, best_thr = ag, float(thr)

    # Prior-reweighted 3-class agreement, Cohen's kappa, binary binder PPV & bootstrap 95% CI
    priors = np.array([args.prior_nb, args.prior_wb, args.prior_sb], dtype=float)
    priors = priors / priors.sum()

    def prior_metrics(ca, cb):
        joint = np.zeros((3, 3), dtype=float)
        for k in (0, 1, 2):
            m = ca == k
            if m.any():
                for j in (0, 1, 2):
                    joint[k, j] = priors[k] * float((cb[m] == j).mean())
        nat_ag = float(np.trace(joint))
        row_m = joint.sum(axis=1)
        col_m = joint.sum(axis=0)
        pe_nat = float(np.dot(row_m, col_m))
        nat_k = (nat_ag - pe_nat) / (1.0 - pe_nat) if pe_nat < 1.0 else 1.0
        # Binary binder (WB+SB) PPV of predictor B against predictor A under target prior
        tp_p = float(joint[1:, 1:].sum())
        fp_p = float(joint[0, 1:].sum())
        ppv_p = tp_p / (tp_p + fp_p) if (tp_p + fp_p) > 0 else 0.0
        return nat_ag, nat_k, ppv_p

    nat_agree, nat_kappa, nat_ppv = prior_metrics(c_a, c_b)
    rng = np.random.default_rng(42)
    boot_ag = []
    for _ in range(2000):
        idx = rng.integers(0, n, size=n)
        ag_i, _, _ = prior_metrics(c_a[idx], c_b[idx])
        boot_ag.append(ag_i)
    nat_ci = [round(float(np.percentile(boot_ag, 2.5)), 4), round(float(np.percentile(boot_ag, 97.5)), 4)]

    out = {
        "n": n,
        "col_a": args.col_a,
        "col_b": args.col_b,
        "higher_is_better": higher,
        "spearman_rho": round(float(rho), 4),
        "spearman_p": float(pval),
        "three_class_agreement_balanced": round(agree_3, 4),
        "cohens_kappa_balanced": round(float(kappa), 4),
        "three_class_agreement_prior_reweighted": round(float(nat_agree), 4),
        "three_class_agreement_prior_ci95": nat_ci,
        "cohens_kappa_prior_reweighted": round(float(nat_kappa), 4),
        "binary_binder_ppv_prior_reweighted": round(float(nat_ppv), 4),
        "binary_agreement_at_cutpoint": round(agree_bin, 4),
        "aligned_col_b_cutpoint": round(best_thr, 4 if higher else 2),
        "aligned_binary_agreement": round(best_agree, 4),
        "cutpoint_offset_ratio": round(best_thr / args.wb_cut, 2) if args.wb_cut else None,
    }
    print(json.dumps(out, indent=2))
    return 0


def cmd_null(args: argparse.Namespace) -> int:
    chance = 1.0 / args.n_classes
    k = int(round(args.accuracy * args.n))
    bt = binomtest(k, args.n, chance, alternative="two-sided")
    ci = bt.proportion_ci(confidence_level=0.95)
    passed = ci.low <= chance <= ci.high
    out = {
        "n": args.n,
        "n_classes": args.n_classes,
        "chance": round(chance, 4),
        "observed_accuracy": round(args.accuracy, 4),
        "exact_binom_ci95": [round(ci.low, 4), round(ci.high, 4)],
        "p_value": round(float(bt.pvalue), 4),
        "status": "PASS (consistent with chance null)" if passed else "FAIL (degenerate null or leakage suspected)",
    }
    print(json.dumps(out, indent=2))
    return 0 if passed else 1


def cmd_snapshot(args: argparse.Namespace) -> int:
    pkgs = {}
    for pkg in ("numpy", "scipy", "pandas", "scikit-learn", "torch", "keras", "mhcflurry"):
        try:
            pkgs[pkg] = importlib.metadata.version(pkg)
        except importlib.metadata.PackageNotFoundError:
            pass
    manifest = {
        "python": platform.python_version(),
        "platform": platform.platform(),
        "packages": pkgs,
        "files": {},
    }
    for p_str in args.paths:
        p = Path(p_str)
        if not p.exists():
            manifest["files"][p_str] = {"error": "not found"}
            continue
        h = hashlib.sha256()
        with p.open("rb") as f:
            for chunk in iter(lambda: f.read(1 << 20), b""):
                h.update(chunk)
        manifest["files"][p_str] = {"bytes": p.stat().st_size, "sha256": h.hexdigest()}
    print(json.dumps(manifest, indent=2))
    return 0


# ---------------------------------------------------------------------------
# Self-contained config-driven manuscript consistency check
# ---------------------------------------------------------------------------
def _read(root: Path, rel: str) -> str:
    return (root / rel).read_text(encoding="utf-8")


def _record(failures: list[str], ok: bool, msg: str) -> None:
    print(("PASS  " if ok else "FAIL  ") + msg)
    if not ok:
        failures.append(msg)


def _check_numbered(text: str, failures: list[str]) -> None:
    head, _, after = text.partition("## References")
    # Exclude title page (affiliation superscripts ^1^, ^2^, ^3^) from citation order check
    m_abs = re.search(r"^## Abstract\b", head, re.M)
    if m_abs:
        head = head[m_abs.start():]
    tail = re.split(r"\n##\s+", after, maxsplit=1)[0]
    head_nocode = re.sub(r"`[^`]*`", "", head)
    raw = re.findall(r"\[(\d+(?:\s*[,–\-]\s*\d+)*)\]|\^(\d+(?:[,\-]\d+)*)\^", head_nocode)
    seen: set[int] = set()
    order: list[int] = []
    for bracket, sup in raw:
        c = bracket or sup
        for part in re.split(r"[,\s]+", c):
            if not part:
                continue
            if re.search(r"[-–]", part):
                a, b = re.split(r"[-–]", part)
                for n in range(int(a), int(b) + 1):
                    if n not in seen:
                        seen.add(n); order.append(n)
            else:
                n = int(part)
                if n not in seen:
                    seen.add(n); order.append(n)
    refs = [int(r) for r in re.findall(r"^(\d+)\.\s", tail, re.M)]
    maxref = max(refs, default=0)
    expected = list(range(1, maxref + 1))
    _record(failures, refs == expected, f"    ref list contiguous 1..{maxref} ({len(refs)} refs)")
    _record(failures, order == expected, f"    AMA first-cite order == 1..{maxref}")
    _record(failures, not (set(refs) - seen), f"    no phantom refs (uncited: {sorted(set(refs) - seen)})")
    _record(failures, not (seen - set(refs)), f"    no orphan cites (unresolved: {sorted(seen - set(refs))})")


def _check_authoryear(text: str, failures: list[str]) -> None:
    head, _, after = text.partition("## References")
    tail = re.split(r"\n##\s+", after, maxsplit=1)[0]
    cite_pat = re.compile(r"([A-Z][A-Za-z'\-]+)(?: et al\.| and (?:[a-z]+ )*[A-Z][A-Za-z'\-]+)?, ((?:19|20)\d\d)")
    cited = {(m.group(1), m.group(2)) for m in cite_pat.finditer(head)}
    refs: dict[str, str] = {}
    for line in tail.splitlines():
        m = re.match(r"^([A-Z][A-Za-z'\-]+) [A-Z]", line)
        if m:
            y = re.search(r"((?:19|20)\d\d)", line)
            refs[m.group(1)] = y.group(1) if y else ""
    cited_surnames = {s for s, _ in cited}
    orphan = sorted(cited_surnames - set(refs))
    phantom = sorted(set(refs) - cited_surnames)
    _record(failures, not orphan, f"    no orphan cites (unlisted first-authors: {orphan})")
    _record(failures, not phantom, f"    no phantom refs (uncited first-authors: {phantom})")


def cmd_check(config_path: Path) -> int:
    cfg = json.loads(config_path.read_text(encoding="utf-8"))
    root = Path(cfg["root"])
    if not root.is_absolute():
        root = (config_path.parent / root).resolve()
    failures: list[str] = []

    print("== 1. Fact tripwires ==")
    tw = cfg.get("tripwires", {})
    for needle, files in tw.get("must_contain", {}).items():
        missing = [f for f in files if needle not in _read(root, f)]
        _record(failures, not missing, f"'{needle}' present in required files (missing: {missing or 'none'})")
    for needle, files in tw.get("must_not_contain", {}).items():
        present = [f for f in files if needle in _read(root, f)]
        _record(failures, not present, f"stale '{needle}' absent (found in: {present or 'none'})")

    print("== 2. References ==")
    for rel, style in cfg.get("references", {}).items():
        text = _read(root, rel)
        print(f"  [{rel}] style={style}")
        if style == "numbered":
            _check_numbered(text, failures)
        elif style == "authoryear":
            _check_authoryear(text, failures)

    print("== 3. Figure dirs ==")
    for d in cfg.get("figure_dirs", []):
        files = [p.name for p in (root / d).glob("*") if p.suffix.lower() in (".pdf", ".eps", ".tiff")]
        print(f"INFO  figures in {d}: {len(files)} ({', '.join(sorted(files)) if files else 'none'})")

    print()
    if failures:
        print(f"AUDIT FAILED — {len(failures)} issue(s):")
        for f in failures:
            print("  - " + f)
        return 1
    print("AUDIT PASSED — all checks clean.")
    return 0


def main() -> int:
    if len(sys.argv) == 1:
        return cmd_check(Path(__file__).resolve().parent / "audit_config.json")

    ap = argparse.ArgumentParser(description="Peptide-MHC benchmark-hygiene & manuscript consistency CLI")
    sub = ap.add_subparsers(dest="cmd", required=True)

    p_cut = sub.add_parser("cutpoint", help="Table 3 items 3-4: rank correlation, cutpoint alignment, prior-reweighted agreement, kappa & PPV")
    p_cut.add_argument("--csv", required=True, help="CSV with two score or percentile-rank columns")
    p_cut.add_argument("--col-a", required=True)
    p_cut.add_argument("--col-b", required=True)
    p_cut.add_argument("--sb-cut", type=float, default=0.5)
    p_cut.add_argument("--wb-cut", type=float, default=2.0)
    p_cut.add_argument("--higher-is-better", action="store_true", help="Treat higher scores as stronger binding (e.g., probability models)")
    p_cut.add_argument("--prior-nb", type=float, default=0.932)
    p_cut.add_argument("--prior-wb", type=float, default=0.051)
    p_cut.add_argument("--prior-sb", type=float, default=0.017)

    p_null = sub.add_parser("null", help="Table 3 item 1: verify random-label control against chance")
    p_null.add_argument("--accuracy", type=float, required=True)
    p_null.add_argument("--n", type=int, required=True)
    p_null.add_argument("--n-classes", type=int, default=3)

    p_snap = sub.add_parser("snapshot", help="Table 3 item 2: record SHA-256 checksums and package versions for datasets/models")
    p_snap.add_argument("paths", nargs="+")

    p_chk = sub.add_parser("check", help="Run config-driven manuscript consistency audit")
    p_chk.add_argument("--config", default=str(Path(__file__).resolve().parent / "audit_config.json"))

    args = ap.parse_args()
    if args.cmd == "cutpoint":
        return cmd_cutpoint(args)
    if args.cmd == "null":
        return cmd_null(args)
    if args.cmd == "snapshot":
        return cmd_snapshot(args)
    return cmd_check(Path(args.config))


if __name__ == "__main__":
    sys.exit(main())
