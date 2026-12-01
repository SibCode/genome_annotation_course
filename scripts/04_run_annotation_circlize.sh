#!/bin/bash
#SBATCH --job-name=annotation_circlize
#SBATCH --partition=pibu_el8
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --mail-user=simon.bertschinger@students.unibe.ch
#SBATCH --mail-type=fail,end
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail
COURSEDIR=/data/courses/genome_annotation_resources/2026
WORKDIR=/data/users/sbertschinger/genome_annotation_course 

OUTDIR="$WORKDIR/output/annotation_circlize"
FASTA_DIR="$WORKDIR/output/EDTA_FLYE"
FAI_FILE="$FASTA_DIR/assembly.fasta.mod.fai"

# Create output directories
mkdir -p logs "$OUTDIR"

cd "$OUTDIR"

# Generate FAI index if it doesn't exist
if [ ! -f "$FAI_FILE" ]; then
    echo "Generating FASTA index..."
    module load SAMtools/1.13-GCC-10.3.0
    apptainer exec -C --bind "$WORKDIR" --bind "$COURSEDIR" --pwd "$FASTA_DIR" \
       "$COURSEDIR/containers/Annotation_analysis_R4.4.sif" \
       samtools faidx "$FASTA_DIR/assembly.fasta.mod"
    echo "FAI index created at $FAI_FILE"
else
    echo "FAI index already exists at $FAI_FILE"
fi

# Run the R script
apptainer exec -C --bind "$WORKDIR" --bind "$COURSEDIR" --bind "$FASTA_DIR" --pwd "$OUTDIR" \
   "$COURSEDIR/containers/Annotation_analysis_R4.4.sif" \
   Rscript --vanilla "$WORKDIR/scripts/04-annotation_circlize.R"