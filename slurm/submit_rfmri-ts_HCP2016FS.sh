#!/usr/bin/env bash
set -euo pipefail

job_name="rfmri-HCP2016FS_HARMONY"

log_dir="/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/slurm/logs"
job_dir="/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/slurm/jobs"

mkdir -p "$log_dir" "$job_dir"

script_path="${job_dir}/${job_name}.sbatch"

cat > "$script_path" <<EOF
#!/usr/bin/env bash
#SBATCH -J ${job_name}
#SBATCH -o ${log_dir}/${job_name}.o%j
#SBATCH -e ${log_dir}/${job_name}.e%j
#SBATCH --account=janine_bijsterbosch
#SBATCH --partition=tier2_cpu
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --mem=40G
#SBATCH -t 24:00:00

set -euo pipefail

bash /ceph/chpc/shared/janine_bijsterbosch_group/Harmony/scripts/idp_extraction/run_rfmri-ts_HCP2016FS.sh
EOF

sbatch "$script_path"

echo "Submitted job: $job_name"
echo "SBATCH script: $script_path"
