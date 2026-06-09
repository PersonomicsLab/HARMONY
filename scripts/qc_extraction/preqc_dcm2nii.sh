#!/usr/bin/env bash

set -euo pipefail
shopt -s nullglob

if [[ $# -ne 1 ]]; then
    echo "Usage: $0 {dataset}"
    echo "Example: $0 BANDA"
    exit 1
fi

command -v jq >/dev/null 2>&1 || { echo "Error: jq not found"; exit 1; }

dataset="$1"

base_dir="/ceph/intradb/archive/CinaB/CCF_${dataset}_STG"
out_dir="/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/output/1_pre-qc/dwi_dcm2nii"

mkdir -p "$out_dir"

out_file="${out_dir}/EffectiveEchoSpacing_${dataset}.tsv"
summary_file="${out_dir}/ConversionSoftware_unique_counts_${dataset}.tsv"

if [[ ! -d "$base_dir" ]]; then
    echo "Error: directory not found: $base_dir"
    exit 1
fi

# Subject-level output
printf "subject\tEffectiveEchoSpacing\tConversionSoftware\tConversionSoftwareVersion\tjson_file\n" > "$out_file"

for subj_dir in "$base_dir"/*; do
    [[ -d "$subj_dir" ]] || continue

    name=$(basename "$subj_dir")

    effective_echo_spacing="MISSING_JSON"
    conversion_software="MISSING_JSON"
    conversion_software_version="MISSING_JSON"
    found_json="NA"

    matches=( "$subj_dir"/unprocessed/Diffusion/"${name}"_dMRI*.json )

    if [[ ${#matches[@]} -gt 0 ]]; then
        json_file="${matches[0]}"

        effective_echo_spacing=$(jq -r '.EffectiveEchoSpacing // "NA"' "$json_file")
        conversion_software=$(jq -r '.ConversionSoftware // "NA"' "$json_file")
        conversion_software_version=$(jq -r '.ConversionSoftwareVersion // "NA"' "$json_file")

        found_json="$json_file"
    fi

    printf "%s\t%s\t%s\t%s\t%s\n" \
        "$name" \
        "$effective_echo_spacing" \
        "$conversion_software" \
        "$conversion_software_version" \
        "$found_json" >> "$out_file"
done

# Summary output: unique ConversionSoftware + ConversionSoftwareVersion combinations
awk -F'\t' '
    NR > 1 {
        key = $3 "\t" $4
        count[key]++
    }
    END {
        print "ConversionSoftware\tConversionSoftwareVersion\tcount"
        for (key in count) {
            print key "\t" count[key]
        }
    }
' "$out_file" | sort -t $'\t' -k3,3nr > "$summary_file"

echo "Saved subject-level file to:"
echo "$out_file"

echo "Saved unique software/version counts to:"
echo "$summary_file"

echo
echo "Unique ConversionSoftware + ConversionSoftwareVersion counts:"
cat "$summary_file"
