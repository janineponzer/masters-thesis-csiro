#!/bin/bash -l
#SBATCH --job-name=mmseqs_similarity_search_array
#SBATCH --array=1-8
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=12G
#SBATCH --time=48:00:00

#SBATCH --output=/home/mi/ponzej97/master_thesis_pandemic_influenza/logs/similarity/mmseqs_similarity_search_%A_%a.out
#SBATCH --error=/home/mi/ponzej97/master_thesis_pandemic_influenza/logs/similarity/mmseqs_similarity_search_%A_%a.err

set -euo pipefail

cleanup() {
    echo "cleanup: removing mmseqs databases for segment ${SEG}"
    for HOST in avian human swine; do
        DB="$WORK_DIR/${HOST}_db_${SEG}"
        rm -f "${DB}" "${DB}".*
    done
}
trap cleanup EXIT

echo "job started on $(date)"
echo "running on nodes: $SLURM_NODELIST"
echo "job ID: $SLURM_JOB_ID, array ID: $SLURM_ARRAY_TASK_ID"

module load mmseqs2/17-b804f


SEG="${SLURM_ARRAY_TASK_ID}"
THREADS="${SLURM_CPUS_PER_TASK:-1}"

HOME_DIR="/home/mi/ponzej97/master_thesis_pandemic_influenza"
SCRATCH_DIR="/scratch3/pon050/master_thesis"

FASTA_DIR="$SCRATCH_DIR/data/fasta/dedup"
WORK_DIR="$SCRATCH_DIR/work/mmseqs_similarity/seg${SEG}"
TMP_ROOT="$SCRATCH_DIR/tmp/mmseqs_similarity_${SLURM_JOB_ID}_seg${SEG}"
RESULT_DIR="$SCRATCH_DIR/results/similarity"

mkdir -p "$FASTA_DIR" "$WORK_DIR" "$TMP_ROOT" "$RESULT_DIR"


echo "creating databases for segment ${SEG}"

for HOST in avian human swine; do
    FASTA="$FASTA_DIR/${HOST}_segment${SEG}_dedup.fasta"
    DB="$WORK_DIR/${HOST}_db_${SEG}"

    if [[ ! -f "$FASTA" ]]; then
        echo "missing FASTA: $FASTA"
        exit 1
    fi
    echo "creating database for ${HOST}, segment ${SEG}"
    mmseqs createdb "$FASTA" "$DB"
done

MINSEQID=(0.8 0.85 0.9 0.95)
COV=(0.8 0.9)

for MIN in "${MINSEQID[@]}"; do
    for C in "${COV[@]}"; do

        echo "running similarity search for min-seq-id=${MIN} , coverage=${C}"

        # pairwise similarity comparisons
        for PAIR in avian_vs_human avian_vs_swine human_vs_swine; do
            QRY="${PAIR%%_vs_*}"
            TGT="${PAIR##*_vs_}"

            IN_DB_QRY="$WORK_DIR/${QRY}_db_${SEG}"
            IN_DB_TGT="$WORK_DIR/${TGT}_db_${SEG}"

            RESULT_DB="$WORK_DIR/results_${PAIR}_seg${SEG}_min${MIN}_cov${C}"
            OUT_TSV="$RESULT_DIR/${PAIR}_seg${SEG}_min${MIN}_cov${C}.tsv"

            TMP_DIR="$TMP_ROOT/tmp_${PAIR}_min${MIN}_cov${C}"
            mkdir -p "$TMP_DIR"

            echo "searching ${PAIR}, segment ${SEG}"
            mmseqs search "$IN_DB_QRY" "$IN_DB_TGT" "$RESULT_DB" "$TMP_DIR" --search-type 3 --min-seq-id "$MIN" -c "$C" --threads "$THREADS"
            
            echo "converting results to tsv"
            mmseqs convertalis --threads 1 "$IN_DB_QRY" "$IN_DB_TGT" "$RESULT_DB" "$OUT_TSV" --format-output query,target,alnlen,fident,qcov,tcov,qlen,qstart,qend,tlen,tstart,tend,evalue

            rm -f "$RESULT_DB" "$RESULT_DB".* 2>/dev/null || true

            shopt -s nullglob
            parts=( "${OUT_TSV}".[0-9]* )
            shopt -u nullglob

            if (( ${#parts[@]} > 0 )); then
                tmp_merge="${OUT_TSV}.merged"
                cat "${parts[@]}" > "$tmp_merge"
                mv "$tmp_merge" "$OUT_TSV"
                rm -f "${OUT_TSV}".[0-9]* "${OUT_TSV}".index.[0-9]*
            else
                rm -f "${OUT_TSV}".index "${OUT_TSV}".index.* 2>/dev/null || true
            fi
            rm -rf "$TMP_DIR"
        done
    done
done

echo "segment ${SEG} done"
echo "cleaning up tmp"
rm -rf "$TMP_ROOT"