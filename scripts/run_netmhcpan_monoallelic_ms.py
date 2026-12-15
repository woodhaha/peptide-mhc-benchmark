#!/usr/bin/env python3
"""Run NetMHCpan-4.1b & 4.2f (both EL_Rank and BA_Rank) in WSL on verified mono-allelic MS ligands."""
import csv, json, subprocess
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent.parent


def is_canonical_unified(allele: str, pep: str) -> bool:
    p2, p3, p9 = pep[1], pep[2], pep[8]
    if allele == "HLA-A*02:01":
        return (p2 in "LMIVAT") and (p9 in "LVIM")
    if allele == "HLA-A*01:01":
        return ((p2 in "TS") or (p3 in "DE")) and (p9 in "YF")
    if allele == "HLA-A*03:01":
        return (p2 in "LVIMTAS") and (p9 in "KRYH")
    if allele == "HLA-B*07:02":
        return (p2 == "P") and (p9 in "LIMFV")
    if allele == "HLA-B*44:03":
        return (p2 in "ED") and (p9 in "FWYLIMV")
    raise ValueError(allele)


def parse_xls(path: Path):
    rows = {}
    with path.open(encoding="utf-8", errors="ignore") as f:
        lines = [l.rstrip("\r\n") for l in f if l.strip()]
    hdr_row = next(i for i, l in enumerate(lines) if "Peptide" in l.split("\t"))
    hdr = [h.strip() for h in lines[hdr_row].split("\t")]
    el_idx = next(i for i, h in enumerate(hdr) if h.lower() in ("el_rank", "%rank_el", "el-rank"))
    ba_idx = next(i for i, h in enumerate(hdr) if h.lower() in ("ba_rank", "%rank_ba", "ba-rank"))
    pep_idx = next(i for i, h in enumerate(hdr) if h.lower() == "peptide")
    for l in lines[hdr_row + 1 :]:
        parts = [p.strip() for p in l.split("\t")]
        if len(parts) > max(el_idx, ba_idx, pep_idx):
            rows[parts[pep_idx]] = (float(parts[el_idx]), float(parts[ba_idx]))
    return rows


def main():
    tmp_dir = ROOT / "02_Data/netmhcpan42/monoallelic_ms"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    # Run NetMHCpan-4.1b and 4.2f on all 5 alleles' non-canonical mono-allelic MS ligands (total 6,123 peptides)
    alleles = [
        ("HLA-A*02:01", "HLA-A02:01", "HLA-A_0201"),
        ("HLA-A*01:01", "HLA-A01:01", "HLA-A_0101"),
        ("HLA-A*03:01", "HLA-A03:01", "HLA-A_0301"),
        ("HLA-B*07:02", "HLA-B07:02", "HLA-B_0702"),
        ("HLA-B*44:03", "HLA-B44:03", "HLA-B_4403"),
    ]
    out = {"alleles": {}}
    for a, nmp_a, safe in alleles:
        peps = [r["peptide"] for r in csv.DictReader((ROOT / f"02_Data/cleaned/ms_eluted_monoallelic_{safe}.csv").open(encoding="utf-8"))]
        nc = [p for p in peps if not is_canonical_unified(a, p)]
        fsa = tmp_dir / f"nc_{safe}.fsa"
        with fsa.open("w", encoding="utf-8", newline="\n") as f:
            for i, p in enumerate(nc):
                f.write(f">p{i}\n{p}\n")
        drv = tmp_dir.drive.rstrip(":").lower()
        rel_posix = tmp_dir.as_posix().split(":", 1)[-1]
        wsl_dir = f"/mnt/{drv}{rel_posix}" if drv else tmp_dir.as_posix()
        res_a = {"n_noncanon": len(nc)}
        for ver, bin_path in [("4.1b", "~/netmhcpan/netMHCpan-4.1/netMHCpan"),
                              ("4.2f", "~/netmhcpan/netMHCpan-4.2/netMHCpan")]:
            xls_name = f"nc_{safe}_{ver}.xls"
            xls_path = tmp_dir / xls_name
            if not xls_path.exists() or xls_path.stat().st_size < 100:
                cmd = (
                    f"mkdir -p ~/netmhcpan/mono_tmp && "
                    f"cp '{wsl_dir}/nc_{safe}.fsa' ~/netmhcpan/mono_tmp/in.fsa && "
                    f"{bin_path} -a {nmp_a} -BA -l 9 -f ~/netmhcpan/mono_tmp/in.fsa "
                    f"-xls -xlsfile ~/netmhcpan/mono_tmp/out.xls > /dev/null && "
                    f"cp ~/netmhcpan/mono_tmp/out.xls '{wsl_dir}/{xls_name}'"
                )
                subprocess.run(["wsl", "bash", "-lc", cmd], check=True)
            parsed = parse_xls(xls_path)
            el_vals = np.array([parsed[p][0] for p in nc if p in parsed])
            ba_vals = np.array([parsed[p][1] for p in nc if p in parsed])
            res_a[ver] = {
                "n_scored": int(len(el_vals)),
                "el_lt2_pct": round(float((el_vals < 2.0).mean() * 100), 2),
                "ba_lt2_pct": round(float((ba_vals < 2.0).mean() * 100), 2),
                "el_median_rank": round(float(np.median(el_vals)), 3),
                "ba_median_rank": round(float(np.median(ba_vals)), 3),
            }
        out["alleles"][a] = res_a
        print(f"  {a:12s} (n={len(nc):4d}) | 4.1b EL={res_a['4.1b']['el_lt2_pct']:5.1f}% BA={res_a['4.1b']['ba_lt2_pct']:5.1f}% | "
              f"4.2f EL={res_a['4.2f']['el_lt2_pct']:5.1f}% BA={res_a['4.2f']['ba_lt2_pct']:5.1f}%", flush=True)

    out_path = ROOT / "02_Data/cleaned/ms_monoallelic_netmhcpan41_42.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"Wrote {out_path}", flush=True)


if __name__ == "__main__":
    main()
