#!/bin/bash -l
#SBATCH --job-name=fasttree_array
#SBATCH --array=1-8
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=24:00:00
#SBATCH --account=OD-236527
#SBATCH --output=c:/Users/janin/master_thesis_pandemic_influenza/logs/fasttree/fasttree_%A_%a.out
#SBATCH --error=c:/Users/janin/master_thesis_pandemic_influenza/logs/fasttree/fasttree_%A_%a.err

set -euo pipefail

echo "job started on $(date)"
echo "running on nodes: $SLURM_NODELIST"
echo "job ID: $SLURM_JOB_ID, array ID: $SLURM_ARRAY_TASK_ID"

module load fasttree/2.1.11


export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
SEG="${SLURM_ARRAY_TASK_ID}"

HOME_DIR="c:/Users/janin/master_thesis_pandemic_influenza"
SCRATCH_DIR="/scratch3/pon050/master_thesis"

MSA_DIR="$HOME_DIR/data/msa/fasttree"
FASTTREE_DIR="$HOME_DIR/results/fasttree"

mkdir -p "$FASTTREE_DIR"

MSA="$MSA_DIR/msa_all_hosts_segment${SEG}.aln"

if [[ ! -f "$MSA" ]]; then
    echo "file not found: $MSA"
    exit 1
fi

echo "creating FastTree for segment ${SEG} with MSA ${MSA}"

FastTree -nt "$MSA" > "$FASTTREE_DIR/fasttree_segment${SEG}.fasttree.nwk"

echo "FastTree for segment ${SEG} completed"
