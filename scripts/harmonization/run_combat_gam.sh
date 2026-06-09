#!/usr/bin/env bash
# -----------------------------------------------------------------------------
# Usage:
#   bash run_combat_gam.sh
#
# Runs combat-gam.R on every CSV in the input directory, writing output files
# with the same filename to the output directory.
# -----------------------------------------------------------------------------
 
INPUT_DIR="/Users/jokerj/Desktop/Personomics/Project_HARMONY_Github/output/5_idp/unharmonized/cleaned"
OUTPUT_DIR="/Users/jokerj/Desktop/Personomics/Project_HARMONY_Github/output/5_idp/harmonized/combat_gam"

CLINICAL="/Users/jokerj/Desktop/Personomics/Project_HARMONY_Github/data/Freeze7_shaps_subset_1rowpp_wAnhedoniaScores.csv"
#or Freeze7_hamd_subset_1rowpp.csv

CLINICAL_COL="shaps_anhedonia_sum"
#or hamd_hamd_total

SCRIPT="/Users/jokerj/Desktop/Personomics/Project_HARMONY_Github/scripts/combat-gam.R"
 
mkdir -p "$OUTPUT_DIR"
 
# Count CSVs for progress reporting
shopt -s nullglob
csvs=("$INPUT_DIR"/*.csv)
total=${#csvs[@]}
 
if [[ $total -eq 0 ]]; then
  echo "❌ No CSV files found in $INPUT_DIR"
  exit 1
fi
 
echo "Found $total CSV file(s) to process."
echo "----------------------------------------"
 
success=0
failed=0
failed_files=()
 
for in_file in "${csvs[@]}"; do
  filename=$(basename "$in_file")
  out_file="$OUTPUT_DIR/$filename"
 
  echo "[$(( success + failed + 1 ))/$total] Processing: $filename"
 
  if Rscript "$SCRIPT" "$in_file" "$out_file" "$CLINICAL" "$CLINICAL_COL"; then
    echo "  ✅ Done: $out_file"
    (( success++ ))
  else
    echo "  ❌ Failed: $filename"
    (( failed++ ))
    failed_files+=("$filename")
  fi
 
  echo "----------------------------------------"
done
 
echo ""
echo "Summary: $success succeeded, $failed failed out of $total."
 
if [[ $failed -gt 0 ]]; then
  echo "Failed files:"
  for f in "${failed_files[@]}"; do
    echo "  - $f"
  done
  exit 1
fi
