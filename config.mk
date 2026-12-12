# Settings of the Makefile. Set the values before the first run.
# Relative paths start at the launch dir. NCBI_API_KEY and NCBI_EMAIL come only from the environment.

IDS            = /net/storage/pr3/plgrid/plggsonstrain/input_mg/combined_SRR_Acc_List.csv
INPUT_DIR      = /net/storage/pr3/plgrid/plggsonstrain/input_mg/input_dataset
STAGING_DIR    = /net/storage/pr3/plgrid/plggsonstrain/output_mg/staging
VALID_DIR      = /net/storage/pr3/plgrid/plggsonstrain/output_mg/gutmap/valid
VALID_LOGS_DIR = /net/storage/pr3/plgrid/plggsonstrain/output_mg/gutmap/valid-logs
DISK_BUDGET    = 35T
KF_ENV         = /path/to/conda/env-with-kingfisher

# Slurm account and partition. Leave them empty to use SBATCH_ACCOUNT and SBATCH_PARTITION.
ACCOUNT        = plgsonstrain-cpu
PARTITION      =

JOB_LOG_DIR    = logs
METHODS        =
HJH_CSV        = hpc-jobs-history.csv
HJH_START      =
