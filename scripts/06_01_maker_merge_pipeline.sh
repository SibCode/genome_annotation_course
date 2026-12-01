#!/bin/bash
#SBATCH --job-name=Merge_Maker_GFF
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --mail-user=simon.bertschinger@students.unibe.ch
#SBATCH --mail-type=fail,end
#SBATCH --account=class-sbl-30004-ws-2026
#SBATCH --reservation=class-sbl-30004-2026-10-30
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail

COURSEDIR=/data/courses/genome_annotation_resources/2026
MAKER_SIF="$COURSEDIR/containers/MAKER_3.01.03.sif"
WORKDIR="$SLURM_SUBMIT_DIR"
OUTDIR=/data/users/sbertschinger/genome_annotation_course/output/MAKER

PREFIX="ALTAI05" 

mkdir -p "$OUTDIR/tmp"
FINALDIR="$OUTDIR/final"
mkdir -p "$FINALDIR"

cd "$OUTDIR"

# --- Step 1: Locate the Master Index ---
shopt -s nullglob
INDEXES=(*.maker.output/*_master_datastore_index.log)

if [ "${#INDEXES[@]}" -eq 0 ]; then
    echo "ERROR: No _master_datastore_index.log found"
    exit 1
elif [ "${#INDEXES[@]}" -gt 1 ]; then
    echo "WARNING: Multiple indexes found. Using first."
fi

INDEX="${INDEXES[0]}"
echo "Found index: $INDEX"

# --- Step 2: Merge GFF and FASTA Files ---
echo "Merging GFF files..."

# 1. Merge GFF with sequence
apptainer exec --cleanenv \
    --env TMPDIR=/tmp \
    --bind "$OUTDIR/tmp":/tmp \
    --bind "$COURSEDIR" \
    --bind "$WORKDIR" \
    --pwd "$OUTDIR" \
    "$MAKER_SIF" \
    gff3_merge -d "$INDEX" -o assembly.all.maker.gff

# 2. Merge GFF without sequence
apptainer exec --cleanenv \
    --env TMPDIR=/tmp \
    --bind "$OUTDIR/tmp":/tmp \
    --bind "$COURSEDIR" \
    --bind "$WORKDIR" \
    --pwd "$OUTDIR" \
    "$MAKER_SIF" \
    gff3_merge -n -d "$INDEX" -o assembly.all.maker.noseq.gff

# 3. Check for existing FASTA files
# If they already exist (from previous run), skip fasta_merge to avoid naming confusion.
# If they don't exist, run fasta_merge.
if [[ -f "assembly.all.maker.proteins.fasta" ]] && [[ -f "assembly.all.maker.transcripts.fasta" ]]; then
    echo "FASTA files already exist. Skipping fasta_merge."
else
    echo "Running fasta_merge to generate FASTA files..."
    apptainer exec --cleanenv \
        --env TMPDIR=/tmp \
        --bind "$OUTDIR/tmp":/tmp \
        --bind "$COURSEDIR" \
        --bind "$WORKDIR" \
        --pwd "$OUTDIR" \
        "$MAKER_SIF" \
        fasta_merge -d "$INDEX" -o assembly
fi

# Verify outputs exist (Check the ACTUAL names present in your directory)
# Based on your ls output, the files are named: assembly.all.maker.proteins.fasta
if [[ ! -f "assembly.all.maker.gff" ]] || [[ ! -f "assembly.all.maker.proteins.fasta" ]]; then
    echo "ERROR: Essential files missing after merge."
    ls -lh *.gff *.fasta
    exit 1
fi

echo "Merge complete. Moving to final directory for ID renaming..."

# --- Step 3: Rename IDs and Copy to Final ---
cd "$FINALDIR"

# Copy the files (using the names that actually exist)
cp "$OUTDIR/assembly.all.maker.gff" "${PREFIX}_.gff"
cp "$OUTDIR/assembly.all.maker.noseq.gff" "${PREFIX}.noseq.gff"
cp "$OUTDIR/assembly.all.maker.proteins.fasta" "${PREFIX}_.proteins.fasta"
cp "$OUTDIR/assembly.all.maker.transcripts.fasta" "${PREFIX}.transcripts.fasta"

echo "Generating ID mapping table with prefix: $PREFIX..."

apptainer exec --cleanenv \
    --env TMPDIR=/tmp \
    --bind "$OUTDIR/tmp":/tmp \
    --bind "$COURSEDIR" \
    --bind "$WORKDIR" \
    --bind "$FINALDIR" \
    --pwd "$FINALDIR" \
    "$MAKER_SIF" \
    maker_map_ids --prefix "$PREFIX" --justify 7 "${PREFIX}.gff" > id.map

echo "Applying ID map to GFF and FASTA files..."

apptainer exec --cleanenv \
    --env TMPDIR=/tmp \
    --bind "$OUTDIR/tmp":/tmp \
    --bind "$COURSEDIR" \
    --bind "$WORKDIR" \
    --bind "$FINALDIR" \
    --pwd "$FINALDIR" \
    "$MAKER_SIF" \
    map_gff_ids id.map "${PREFIX}.gff"

apptainer exec --cleanenv \
    --env TMPDIR=/tmp \
    --bind "$OUTDIR/tmp":/tmp \
    --bind "$COURSEDIR" \
    --bind "$WORKDIR" \
    --bind "$FINALDIR" \
    --pwd "$FINALDIR" \
    "$MAKER_SIF" \
    map_fasta_ids id.map "${PREFIX}.proteins.fasta"

apptainer exec --cleanenv \
    --env TMPDIR=/tmp \
    --bind "$OUTDIR/tmp":/tmp \
    --bind "$COURSEDIR" \
    --bind "$WORKDIR" \
    --bind "$FINALDIR" \
    --pwd "$FINALDIR" \
    "$MAKER_SIF" \
    map_fasta_ids id.map "${PREFIX}.transcripts.fasta"

apptainer exec --cleanenv \
    --env TMPDIR=/tmp \
    --bind "$OUTDIR/tmp":/tmp \
    --bind "$COURSEDIR" \
    --bind "$WORKDIR" \
    --bind "$FINALDIR" \
    --pwd "$FINALDIR" \
    "$MAKER_SIF" \
    map_gff_ids id.map "${PREFIX}.noseq.gff"

# Cleanup
rm -f "${PREFIX}"* id.map

echo "Final annotation files in $FINALDIR:"
ls -lh "$FINALDIR"
echo "Pipeline finished successfully!"