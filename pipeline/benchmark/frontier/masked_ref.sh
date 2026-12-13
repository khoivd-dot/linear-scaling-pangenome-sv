#!/bin/bash
# masked_ref.sh CHR22.fa PARTNERS.fa ELSEWHERE.fa OUT.fa
# The realistic test 2 PanGenie-index reference (docs/frontier/FRONTIER_REALISTIC2.md): chr22 masked with N outside
# chr22:18,400,001-21,700,000 (coordinates kept), the 60 SD-partner intervals, and one record per candidate panel
# k-mer seen elsewhere in GRCh38. Graph k-mers elsewhere on chr22 then cannot collect stray recruited reads, which had
# put PanGenie's coverage estimate at 1 (FRONTIER_GENOTYPING_NEXT.md).
set -euo pipefail
python3 - "$1" "$4" <<'PY'
import sys
name, seq = None, []
for line in open(sys.argv[1]):
    if line.startswith(">"):
        name = line
    else:
        seq.append(line.strip())
s = "".join(seq); lo, hi = 18_400_000, 21_700_000
s = "N" * lo + s[lo:hi] + "N" * (len(s) - hi)
with open(sys.argv[2], "w") as o:
    o.write(name)
    for i in range(0, len(s), 60):
        o.write(s[i:i + 60] + "\n")
PY
cat "$2" "$3" >> "$4"
echo "masked reference: $(grep -c '>' "$4") records ($(grep -c '>' "$3") elsewhere k-mers)"
