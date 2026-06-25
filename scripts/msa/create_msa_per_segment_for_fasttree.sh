#!/bin/bash -l
#SBATCH --job-name=mafft_msa_array
#SBATCH --array=1-8
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=12G
#SBATCH --time=24:00:00

#SBATCH --output=/home/mi/ponzej97/master_thesis_pandemic_influenza/logs/msa/mafft_msa_%A_%a.out
#SBATCH --error=/home/mi/ponzej97/master_thesis_pandemic_influenza/logs/msa/mafft_msa_%A_%a.err

set -euo pipefail

echo "job started on $(date)"
echo "running on nodes: $SLURM_NODELIST"
echo "job ID: $SLURM_JOB_ID, array ID: $SLURM_ARRAY_TASK_ID"

module load mafft


SEG="${SLURM_ARRAY_TASK_ID}"
THREADS="${SLURM_CPUS_PER_TASK:-1}"

HOME_DIR="/home/mi/ponzej97/master_thesis_pandemic_influenza"
SCRATCH_DIR="/scratch3/pon050/master_thesis"

FASTA_DIR="$SCRATCH_DIR/data/fasta/dedup"
ALL_HOSTS_DIR="$SCRATCH_DIR/data/fasta/all_hosts"

MSA_DIR="$HOME_DIR/data/msa/fasttree"
LOG_DIR="$HOME_DIR/logs/mafft/all_hosts_msa"

mkdir -p "$ALL_HOSTS_DIR" "$MSA_DIR" "$LOG_DIR"


ALL_HOSTS_FASTA="$ALL_HOSTS_DIR/all_hosts_segment${SEG}.fasta"

MSA_OUT="$MSA_DIR/msa_all_hosts_segment${SEG}.aln"
LOG_OUT="$LOG_DIR/mafft_all_hosts_segment${SEG}.log"

: > "$ALL_HOSTS_FASTA"

echo "concatenate fasta files of segment ${SEG}"

HOSTS=("avian" "human" "swine")

missing=0
for host in "${HOSTS[@]}"; do
    FASTA="${FASTA_DIR}/${host}_segment${SEG}_dedup.fasta"
    if [[ ! -f "$FASTA" ]]; then
        echo "file not found: $FASTA"
        missing=1
        continue
    fi
    cat "$FASTA" >> "$ALL_HOSTS_FASTA"
done

if [[ "$missing" -eq 1 ]]; then
    echo "one or more host FASTAs missing for segment ${SEG}"
    exit 1
fi

IN_COUNT=$(grep -c "^>" "$ALL_HOSTS_FASTA" || true)
echo "number of sequences in combined fasta: $IN_COUNT"

echo "creating MSA for segment ${SEG}"

mafft --auto --thread "$THREADS" "$ALL_HOSTS_FASTA" > "$MSA_OUT" 2> "$LOG_OUT"

OUT_COUNT=$(grep -c "^>" "$MSA_OUT" || true)
echo "number of sequences in output alignment: $OUT_COUNT"

if [[ "$IN_COUNT" -ne "$OUT_COUNT" ]]; then
    echo "warning: sequence count doesn't match"
else
    echo "sequence counts match"
fi

echo "MSA including all hosts for segment ${SEG} completed"