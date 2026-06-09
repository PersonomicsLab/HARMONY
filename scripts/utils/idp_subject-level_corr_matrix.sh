#!/usr/bin/env bash
set -euo pipefail

module load python

input_csv="$1"
out_dir="$2"
n_subjects="${3:-all}"

mkdir -p "$out_dir"

python3 - "$input_csv" "$out_dir" "$n_subjects" <<'PY'
import sys
import pandas as pd
import numpy as np
from pathlib import Path

input_csv = Path(sys.argv[1])
out_dir = Path(sys.argv[2])
n_subjects = sys.argv[3]

df = pd.read_csv(input_csv)

fc_cols = [c for c in df.columns if c.startswith("fc")]
fc_cols = sorted(fc_cols, key=lambda x: int(x.replace("fc", "")))

n_fc = len(fc_cols)
n_node = int(np.sqrt(n_fc))

if n_node * n_node != n_fc:
    raise ValueError(f"Number of FC columns ({n_fc}) is not a square matrix.")

if n_subjects != "all":
    df = df.head(int(n_subjects))

labels = [f"ica{i}" for i in range(1, n_node + 1)]

for _, row in df.iterrows():
    subj = str(row["src_subject_id"])
    values = row[fc_cols].to_numpy(dtype=float)

    mat = values.reshape(n_node, n_node)

    out_file = out_dir / f"{subj}.csv"
    pd.DataFrame(mat, index=labels, columns=labels).to_csv(out_file)

print(f"Saved {len(df)} subject-level matrices to: {out_dir}")
PY
