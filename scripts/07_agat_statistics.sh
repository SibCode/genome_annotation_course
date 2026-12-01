#!/bin/bash
#SBATCH --job-name=AGAT_Statistics
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --mail-user=simon.bertschinger@students.unibe.ch
#SBATCH --mail-type=fail,end
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%err

set -euo pipefail

# --- Absolute paths (Matching IPR_Annotation script) ---
COURSEDIR=/data/courses/genome_annotation_resources/2026
PROJECT_ROOT=/data/users/sbertschinger/genome_annotation_course
OUTDIR="$PROJECT_ROOT/output/MAKER"
FINALDIR="$OUTDIR/final"

# --- Container Definition ---
AGAT_SIF="$COURSEDIR/containers/AGAT_v1.4.1.sif"

# --- Input Files ---
PREFIX="ALTAI05"
INPUT_GFF="filtered.genes.renamed.gff3"
OUTPUT_STAT="annotation.stat"

# --- Guard Clause ---
if [[ ! -f "$FINALDIR/$INPUT_GFF" ]]; then
    echo "ERROR: Input GFF file not found at $FINALDIR/$INPUT_GFF"
    echo "Please ensure the IPR_Annotation pipeline has completed successfully."
    exit 1
fi

# --- Setup ---
cd "$FINALDIR"

echo "=== Starting AGAT Annotation Statistics ==="
echo "Input GFF:  $INPUT_GFF"
echo "Output:     $OUTPUT_STAT"
echo "Working Dir: $FINALDIR"

# --- Execute AGAT ---
apptainer exec --cleanenv \
    --bind "$COURSEDIR" \
    --bind "$PROJECT_ROOT" \
    --pwd "$FINALDIR" \
    "$AGAT_SIF" \
    agat_sp_statistics.pl \
        --gff "$INPUT_GFF" \
        --output "$OUTPUT_STAT"

echo "=== AGAT Statistics Complete ==="
echo "Results saved to: $FINALDIR/$OUTPUT_STAT"
echo ""
echo "Key metrics summary (first 20 lines):"
head -n 20 "$OUTPUT_STAT"