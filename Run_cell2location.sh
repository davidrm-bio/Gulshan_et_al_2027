#!/bin/bash
#SBATCH --time=48:00:00
#SBATCH --job-name=cell2location
#SBATCH --partition=gpu-unlimited
#SBATCH --gres=gpu:1
#SBATCH --output=c2l_Hamza_%j.out
#SBATCH --error=c2l_Hamza_%j.err

echo "Job ID: $SLURM_JOB_ID"
echo "Node: $(hostname)"
echo "Start: $(date '+%d/%m/%Y %H:%M:%S')"

python /home/drodriguez/code_repo/requests/davidrodriguezmorales/request_261120_Mouse_cell2location_Hamza/Run_cell2location.py

status=$?

echo "End: $(date '+%d/%m/%Y %H:%M:%S')"
echo "Exit status: $status"

exit $status
