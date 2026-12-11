#!/bin/bash
# NetMHCpan 4.1 vs 4.2 comparison — identical protocol on all manuscript evaluation sets.
# Run inside WSL: bash /mnt/f/Researching/Peptide\ epitope/scripts/run_netmhcpan42_compare.sh
# Requires: ~/netmhcpan/netMHCpan-4.1 and ~/netmhcpan/netMHCpan-4.2 (Linux_x86_64 package)
set -e
BASE=~/netmhcpan
IN=$BASE/compare42
mkdir -p "$IN"
SRC="/mnt/f/Researching/Peptide epitope/02_Data/netmhcpan42"
cp "$SRC"/nc125_*.fsa "$SRC"/msnc_*.fsa "$IN"/ 2>/dev/null || true

run() { # run <version_dir> <allele> <fsa> <out>
  local vdir=$1 allele=$2 fsa=$3 out=$4
  if [ -s "$out" ] && grep -q "^Pos" "$out"; then
    echo "skip (exists): $out"
    return
  fi
  (cd "$vdir" && ./netMHCpan -a "$allele" -f "$fsa" -l 9 -BA -xls -xlsfile "$out" > "${out%.xls}.stdout" 2>&1)
  echo "done: $out"
}

for V in 4.1 4.2; do
  VDIR=$BASE/netMHCpan-$V
  [ -x "$VDIR/netMHCpan" ] || { echo "MISSING $VDIR/netMHCpan"; exit 1; }
  TAG=nmp${V/./}
  run "$VDIR" HLA-A02:01 "$BASE/pep519.fsa"  "$IN/${TAG}_519.xls"
  run "$VDIR" HLA-A02:01 "$BASE/pep42.fsa"   "$IN/${TAG}_42.xls"
  run "$VDIR" HLA-A02:01 "$BASE/pep6524.fsa" "$IN/${TAG}_6524.xls"
  for A in HLA-A01:01 HLA-A02:01 HLA-A03:01 HLA-B07:02 HLA-B44:03; do
    FA=$(echo "$A" | sed 's/://')
    run "$VDIR" "$A" "$IN/nc125_${FA}.fsa" "$IN/${TAG}_nc125_${FA}.xls"
  done
  run "$VDIR" HLA-A02:01 "$IN/msnc_HLA-A0201.fsa" "$IN/${TAG}_msnc_HLA-A0201.xls"
  run "$VDIR" HLA-A01:01 "$IN/msnc_HLA-A0101.fsa" "$IN/${TAG}_msnc_HLA-A0101.xls"
done
echo ALL-DONE
