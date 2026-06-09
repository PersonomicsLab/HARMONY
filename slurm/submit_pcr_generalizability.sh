#!/usr/bin/env bash
set -euo pipefail

job_name="pcr-generalizability"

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
#SBATCH --mem=200G
#SBATCH -t 60:00:00
#SBATCH --exclude=highmem01

set -euo pipefail

source /ceph/chpc/shared/janine_bijsterbosch_group/Harmony/scripts/utils/harmony_py/bin/activate

python /ceph/chpc/shared/janine_bijsterbosch_group/Harmony/scripts/analysis/pcr_generalizability.py
EOF

sbatch "$script_path"

echo "Submitted job: $job_name"
echo "SBATCH script: $script_path"
