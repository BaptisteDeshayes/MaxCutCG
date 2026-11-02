#!/bin/bash
#SBATCH --job-name=CG_MAXCUT_GAS
#SBATCH --array=0-12
#SBATCH --output=job-%A_%a.out
#SBATCH --error=job-%A_%a.err
#SBATCH --cpus-per-task=1

source ~/miniconda3/etc/profile.d/conda.sh
conda activate maxcutCG


INSTANCES=(
    "Instances_MAX-CUT/rudy_all/g05_60.0"
    "Instances_MAX-CUT/rudy_all/g05_80.0"
    "Instances_MAX-CUT/rudy_all/g05_100.0"
    "Instances_MAX-CUT/rudy_all/pm1d_80.0"
    "Instances_MAX-CUT/rudy_all/pm1d_100.0"
    "Instances_MAX-CUT/rudy_all/pm1s_80.0"
    "Instances_MAX-CUT/rudy_all/pm1s_100.0"
    "Instances_MAX-CUT/rudy_all/pw01_100.0"
    "Instances_MAX-CUT/rudy_all/pw05_100.0"
    "Instances_MAX-CUT/rudy_all/pw09_100.0"
    "Instances_MAX-CUT/rudy_all/w01_100.0"
    "Instances_MAX-CUT/rudy_all/w05_100.0"
    "Instances_MAX-CUT/rudy_all/w09_100.0"
)


INSTANCE="${INSTANCES[$SLURM_ARRAY_TASK_ID]}"


echo "Instance: $INSTANCE | Run: $RUN | p=10"
python3 ColumnGeneration.py "$INSTANCE" 10 gas result_gas_all.csv 10




