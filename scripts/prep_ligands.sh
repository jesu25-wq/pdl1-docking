#!/usr/bin/env bash
set -u

INPUT="ligands/library.smi"
OUTDIR="ligands/pdbqt"
LOG="ligands/prep_failures.log"
: > "$LOG"

total=0
ok=0
fail=0

while IFS=$'\t' read -r smi name; do
    [ -z "$smi" ] && continue
    total=$((total + 1))
    out="${OUTDIR}/${name}.pdbqt"
    if obabel -:"${smi}" -O "$out" --gen3d -p 7.4 --minimize --ff MMFF94 --steps 500 --partialcharge gasteiger 2>/dev/null \
       && [ -s "$out" ] && grep -q "^ATOM" "$out" && ! grep -qi "nan" "$out"; then
        ok=$((ok + 1))
    else
        rm -f "$out"
        echo "$name" >> "$LOG"
        fail=$((fail + 1))
    fi
done < "$INPUT"

echo "=== LIGAND PREP SUMMARY ==="
echo "Total input: $total"
echo "Succeeded:   $ok"
echo "Failed:      $fail"
if [ "$fail" -gt 0 ]; then
    echo "Failed IDs saved to $LOG"
fi
