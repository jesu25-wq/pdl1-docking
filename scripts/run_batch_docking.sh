#!/usr/bin/env bash
set -u

CONFIG="configs/vina_config.txt"
LIG_DIR="ligands/pdbqt"
POSE_DIR="docking/poses"
LOG_DIR="docking/logs"

files=("$LIG_DIR"/*.pdbqt)
total=${#files[@]}
count=0
skipped=0
failed=0

echo "Starting batch docking of $total ligands..."
start_time=$(date +%s)

for lig in "${files[@]}"; do
    count=$((count + 1))
    name=$(basename "$lig" .pdbqt)
    out_pose="${POSE_DIR}/${name}_out.pdbqt"
    out_log="${LOG_DIR}/${name}.log"

    if [ -s "$out_log" ] && grep -qE "^[[:space:]]+1[[:space:]]+-" "$out_log"; then
        skipped=$((skipped + 1))
        continue
    fi

    echo "[$count/$total] Docking $name ..."
    if ! vina --config "$CONFIG" --ligand "$lig" --out "$out_pose" > "$out_log" 2>&1; then
        echo "  WARNING: Vina failed for $name"
        failed=$((failed + 1))
    fi
done

end_time=$(date +%s)
elapsed=$((end_time - start_time))
echo "=== BATCH DOCKING COMPLETE ==="
echo "Total: $total | Skipped (already done): $skipped | Failed: $failed | Elapsed: ${elapsed}s"
