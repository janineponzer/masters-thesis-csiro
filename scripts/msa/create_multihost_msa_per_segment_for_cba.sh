#!/bin/bash -l

set -euo pipefail

THREADS=$(nproc)
THREADS=$(( THREADS > 8 ? 8 : THREADS ))

HOME_DIR="/home/mi/ponzej97/master_thesis_pandemic_influenza"

FASTA_DIR="$HOME_DIR/results/multihost/multihost_fasta"
MSA_DIR="$HOME_DIR/results/multihost/multihost_msa"
LOG_DIR="$HOME_DIR/logs/mafft"

mkdir -p "$MSA_DIR" "$LOG_DIR"

HOSTS=("avian" "human" "swine")
SEGMENTS=(1 2 3 4 5 6 7 8)

for SEG in "${SEGMENTS[@]}"; do
    for HOST in "${HOSTS[@]}"; do

        MULTIHOST_FASTA="$FASTA_DIR/fasta_multihost_class_${HOST}_segment${SEG}.fasta"
        MSA_OUT="$MSA_DIR/msa_multihost_class_${HOST}_segment${SEG}.aln"
        LOG_OUT="$LOG_DIR/mafft_msa_multihost_class_${HOST}_segment${SEG}.log"

        if [[ ! -f "$MULTIHOST_FASTA" ]]; then
            echo "WARNING: input fasta not found, skipping: $MULTIHOST_FASTA"
            continue
        fi

        echo "creating multihost MSA for host ${HOST}, segment ${SEG} (threads=$THREADS)"

        mafft --auto --thread "$THREADS" "$MULTIHOST_FASTA" > "$MSA_OUT" 2> "$LOG_OUT"

        echo "done: $MSA_OUT"

    done
done

echo "msa for all hosts and all segments done"