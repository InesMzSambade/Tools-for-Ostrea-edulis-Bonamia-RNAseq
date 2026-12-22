#!/bin/bash
#SBATCH -t 12:00:00
#SBATCH -c 12
#SBATCH --mem=32G
#SBATCH -J rarefaction
#SBATCH --array=0-2
#SBATCH -o rarefaction_%A_%a.out
#SBATCH -e rarefaction_%A_%a.err

# Bonamia ostreae transcript recovery: RNA-seq rarefaction analysis.
# Run from the project directory with:
#   sbatch Rarefaction_Bonamia.sh
# Alternatively, run one sample without SLURM:
#   bash Rarefaction_Bonamia.sh L03_7
# Repeat for L03_8 and L05_34.
# Other studies can supply a sample ID as the first argument, change
# SAMPLES for an array job, and adjust the path variables below.
# Use a new output directory when changing the inputs or reference;
# completed subsamples in an existing output directory are reused.
# Requirements: seqtk 1.3, Singularity 4.3.3, gzip, awk, and an
# RSEM reference prepared with STAR from the original genome and annotation.
# Use the same STAR/RSEM container and reference index as the RNA-seq pipeline.
# The original analysis used the following Galaxy container:
# depot.galaxyproject.org-singularity-mulled-v2-cf0123ef83b3c38c13e3b0696a3f285d3f20f15b-64aad4a4e144878400649e71f42105311be7ed87-0.img
# On CESGA, the original modules were cesga/2025 and singularity/4.3.3.
# Load the appropriate software before running this script.

set -euo pipefail

# Configuration: paths are relative to the project directory by default.
# Override these variables as needed, e.g. export INDEX=/path/to/rsem/genome.
BASE=$(cd "${BASE:-${SLURM_SUBMIT_DIR:-$PWD}}" && pwd)
SEQTK=${SEQTK:-seqtk}
THREADS=${THREADS:-${SLURM_CPUS_PER_TASK:-12}}
FASTQ_DIR=${FASTQ_DIR:-$BASE/trimgalore}
RESULT_DIR=${RESULT_DIR:-$BASE/rarefaction}
INDEX=${INDEX:-$BASE/reference/rsem/genome}
CONTAINER=${CONTAINER:-$BASE/containers/depot.galaxyproject.org-singularity-mulled-v2-cf0123ef83b3c38c13e3b0696a3f285d3f20f15b-64aad4a4e144878400649e71f42105311be7ed87-0.img}
# External index/container paths are allowed; their directories are mounted below.
INDEX=$(realpath "$INDEX")
CONTAINER=$(realpath "$CONTAINER")

SAMPLES=(L03_7 L03_8 L05_34)
SAMPLE=${1:-${SAMPLES[${SLURM_ARRAY_TASK_ID:-0}]:-}}
if [[ ! "$SAMPLE" =~ ^[A-Za-z0-9][A-Za-z0-9._-]*$ ]]; then
    echo "ERROR: provide a valid sample ID or SLURM array index." >&2
    exit 1
fi

# Use the trimmed paired FASTQ files from the Bonamia pipeline, not the raw host reads.
R1=$FASTQ_DIR/${SAMPLE}_1_val_1.fq.gz
R2=$FASTQ_DIR/${SAMPLE}_2_val_2.fq.gz
ROOT=$RESULT_DIR/$SAMPLE/curve
mkdir -p "$ROOT"
ROOT=$(realpath "$ROOT")

# Check required tools and inputs before starting.
command -v "$SEQTK" >/dev/null
command -v singularity >/dev/null
test -s "$R1"
test -s "$R2"
test -s "$INDEX.grp"
test -s "$CONTAINER"

# Original fractions and random seeds: 50 runs per sample.
FRACTIONS=(0.001 0.002 0.0035 0.005 0.01 0.02 0.05 0.10 0.25 0.50)
SEEDS=(11 22 33 44 55)
HEADER=$'sample\tseed\tfraction\tinput_reads\tuniquely_mapped\tunique_mapping_pct\tgenes_TPM5'

for FRACTION in "${FRACTIONS[@]}"; do
    for SEED in "${SEEDS[@]}"; do
        TAG="f${FRACTION}_s${SEED}"
        OUT=$ROOT/$TAG
        PREFIX=$OUT/${SAMPLE}_${TAG}
        mkdir -p "$OUT"
        echo "Sample: $SAMPLE | Fraction: $FRACTION | Seed: $SEED"

        # Resume interrupted analyses without repeating completed runs.
        if [[ -f "$OUT/done.ok" && -s "$OUT/result.tsv" ]]; then
            echo "Already completed. Skipping."
            continue
        fi
        rm -f "$OUT/R1.fq.gz" "$OUT/R2.fq.gz" "$OUT/done.ok"
        rm -rf "$OUT/tmp"
        mkdir -p "$OUT/tmp"

        # Subsample both mates with the same seed and fraction to preserve
        # pairing, assuming the original FASTQ files are synchronized.
        "$SEQTK" sample -s"$SEED" "$R1" "$FRACTION" | gzip > "$OUT/R1.fq.gz"
        "$SEQTK" sample -s"$SEED" "$R2" "$FRACTION" | gzip > "$OUT/R2.fq.gz"

        # Count read pairs and check that the mate files have equal counts.
        N1=$(zcat "$OUT/R1.fq.gz" | awk 'END{print NR/4}')
        N2=$(zcat "$OUT/R2.fq.gz" | awk 'END{print NR/4}')
        if [[ "$N1" -eq 0 || "$N1" -ne "$N2" ]]; then
            echo "ERROR: Empty or unmatched R1/R2 files: $N1 vs $N2" >&2
            exit 1
        fi

        # Align reads with STAR and quantify gene expression with RSEM.
        # All quantification parameters are unchanged from the original runs.
        singularity exec --no-home --pid \
            -B "$BASE" -B "$(dirname "$INDEX")" -B "$ROOT" \
            "$CONTAINER" \
            rsem-calculate-expression \
                --num-threads "$THREADS" \
                --temporary-folder "$OUT/tmp" \
                --paired-end \
                --star \
                --star-output-genome-bam \
                --star-gzipped-read-file \
                --estimate-rspd \
                --seed 1 \
                "$OUT/R1.fq.gz" "$OUT/R2.fq.gz" "$INDEX" "$PREFIX"

        # Extract unique mapping statistics and count genes with TPM >= 5.
        LOG=${PREFIX}.log
        GENES=${PREFIX}.genes.results
        test -s "$GENES"

        # The original runs reported STAR statistics in the RSEM log.
        # If they are not present there, look for a STAR final log
        # within the current subsample directory before removing temporary files.
        if [[ ! -s "$LOG" ]] || ! grep -q 'Uniquely mapped reads number' "$LOG"; then
            mapfile -t STAR_LOGS < <(find "$OUT" -type f -name '*Log.final.out')
            if [[ ${#STAR_LOGS[@]} -ne 1 ]]; then
                echo "ERROR: could not identify an unambiguous STAR statistics log for $TAG" >&2
                exit 1
            fi
            LOG=${STAR_LOGS[0]}
        fi

        UNIQUE=$(awk -F'|' '/Uniquely mapped reads number/ {gsub(/[[:space:]]/,"",$2); value=$2} END{print value}' "$LOG")
        PCT=$(awk -F'|' '/Uniquely mapped reads %/ {gsub(/[[:space:]%]/,"",$2); value=$2} END{print value}' "$LOG")
        if [[ ! "$UNIQUE" =~ ^[0-9]+$ || ! "$PCT" =~ ^[0-9]+([.][0-9]+)?$ ]]; then
            echo "ERROR: missing or invalid STAR mapping statistics for $TAG" >&2
            exit 1
        fi

        # RSEM gene-level output has TPM in column 6; also check the header.
        TPM5=$(awk -F '\t' 'NR==1 {for(i=1;i<=NF;i++) if($i=="TPM") col=i; if(!col) exit 1; next} $col>=5 {n++} END{if(col) print n+0}' "$GENES")
        [[ "$TPM5" =~ ^[0-9]+$ ]]
        # Preserve the statistics log even if STAR wrote it in a temporary directory.
        cp "$LOG" "$OUT/mapping_statistics.log"

        printf '%s\n' "$HEADER" > "$OUT/result.tsv"
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
            "$SAMPLE" "$SEED" "$FRACTION" "$N1" "$UNIQUE" "$PCT" "$TPM5" \
            >> "$OUT/result.tsv"

        # Remove large intermediate files; retain logs and expression results.
        rm -f "$OUT/R1.fq.gz" "$OUT/R2.fq.gz"
        rm -f "${PREFIX}.STAR.genome.bam" "${PREFIX}.transcript.bam"
        rm -rf "$OUT/tmp"
        touch "$OUT/done.ok"
        echo "Completed: $TAG | Unique mapped: $UNIQUE | Genes TPM >= 5: $TPM5"
    done
done

# Combine all 50 results for the current sample in the original TSV format.
# input_reads and uniquely_mapped count paired-end fragments (read pairs),
# not individual mates. genes_TPM5 counts genes with TPM >= 5.
SUMMARY=$ROOT/rarefaction_summary.tsv
printf '%s\n' "$HEADER" > "$SUMMARY"
for FRACTION in "${FRACTIONS[@]}"; do
    for SEED in "${SEEDS[@]}"; do
        RESULT=$ROOT/f${FRACTION}_s${SEED}/result.tsv
        test -s "$RESULT"
        tail -n 1 "$RESULT" >> "$SUMMARY"
    done
done

echo "Rarefaction finished: $SAMPLE"
echo "Summary: $SUMMARY"
