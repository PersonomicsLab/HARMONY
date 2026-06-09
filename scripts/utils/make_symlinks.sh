#!/bin/bash
# Usage: ./make_symlinks.sh AABConly_list.txt HCAonly_list.txt
# ./make_symlinks.sh AABConly_BalsaRelease1_BulkImgList2214_2025-10-10_MR.txt HCAonly_BalsaRelease1_BulkImgList2214_2025-10-10_MR.txt

set -euo pipefail

AABC_LIST=$1
HCA_LIST=$2

AABC_BASE="/ceph/intradb/archive/CinaB/AABC_STG"
HCA_BASE="/ceph/intradb/archive/CinaB/CCF_HCA_STG"
TARGET_DIR="R2"

mkdir -p "$TARGET_DIR"

echo "Creating symlinks for AABC..."
while read -r folder; do
    src="$AABC_BASE/$folder"
    dest="$TARGET_DIR/$folder"
    if [ -d "$src" ]; then
        ln -s "$src" "$dest"
    else
        echo "Missing (AABC): $src"
    fi
done < "$AABC_LIST"

echo "Creating symlinks for HCA..."
while read -r folder; do
    src="$HCA_BASE/$folder"
    dest="$TARGET_DIR/$folder"
    if [ -d "$src" ]; then
        ln -s "$src" "$dest"
    else
        echo "Missing (HCA): $src"
    fi
done < "$HCA_LIST"

echo "Done."

