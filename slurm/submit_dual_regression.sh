#!/usr/bin/env bash
set -euo pipefail

datasets=("ANXPE" "BANDA" "MDD" "STACT")
dims=(25 200)

log_dir="/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/slurm/logs"
mkdir -p "$log_dir" jobs

for dataset in "${datasets[@]}"; do
  for ica_dim in "${dims[@]}"; do

    job_name="rfmri-dr_${dataset}_ica${ica_dim}"
    script_path="$log_dir/../jobs/${job_name}.sbatch"

    cat > "$script_path" <<EOF
#!/usr/bin/env bash
#SBATCH -J ${job_name}
#SBATCH -o ${log_dir}/${job_name}.o%j
#SBATCH -e ${log_dir}/${job_name}.e%j
#SBATCH --account=janine_bijsterbosch
#SBATCH --partition=tier2_cpu
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --mem=60G
#SBATCH -t 12:00:00

set -euo pipefail

source /ceph/chpc/shared/janine_bijsterbosch_group/Harmony/scripts/utils/harmony_py/bin/activate
bash  /ceph/chpc/shared/janine_bijsterbosch_group/Harmony/slurm/run_dual_regression.sh ${dataset} ${ica_dim}
EOF

    sbatch "$script_path"
  done
done
