#!/bin/bash
#SBATCH --job-name=IPR_Annotation
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --mail-user=simon.bertschinger@students.unibe.ch
#SBATCH --mail-type=fail,end
#SBATCH --account=class-sbl-30004-ws-2026
#SBATCH --reservation=class-sbl-30004-2026-10-30
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail

# --- Absolute paths ---
COURSEDIR=/data/courses/genome_annotation_resources/2026
PROJECT_ROOT=/data/users/sbertschinger/genome_annotation_course
OUTDIR="$PROJECT_ROOT/output/MAKER"
FINALDIR="$OUTDIR/final"

# --- Containers ---
IPR_SIF="$COURSEDIR/containers/InterProScan_5.70.sif"
MAKER_SIF="$COURSEDIR/containers/MAKER_3.01.03.sif"
ANALYSIS_SIF="$COURSEDIR/containers/Annotation_analysis_R4.4.sif"

# --- Input files ---
PREFIX="ALTAI05"
PROTEIN_FILE="${PREFIX}.proteins.fasta"
GFF_FILE="${PREFIX}.gff"

# --- Guard clauses ---
if [[ ! -f "$FINALDIR/$PROTEIN_FILE" ]]; then
    echo "ERROR: Protein file not found at $FINALDIR/$PROTEIN_FILE"
    exit 1
fi

if [[ ! -f "$FINALDIR/$GFF_FILE" ]]; then
    echo "ERROR: GFF file not found at $FINALDIR/$GFF_FILE"
    exit 1
fi

if [[ ! -d "$COURSEDIR/data/interproscan-5.70-102.0/data" ]]; then
    echo "ERROR: InterProScan data directory not found."
    exit 1
fi

# --- Setup ---
mkdir -p "$FINALDIR/tmp" logs
cd "$FINALDIR"

echo "=== Starting InterProScan Annotation Pipeline ==="
echo "Input Protein: $PROTEIN_FILE"
echo "Input GFF:     $GFF_FILE"
echo "Working dir:   $FINALDIR"

# --- Step 1: Run InterProScan ---
echo "Step 1: Running InterProScan (Pfam + GO terms)..."

apptainer exec --cleanenv \
    --env TMPDIR=/temp \
    --bind "$COURSEDIR/data/interproscan-5.70-102.0/data:/opt/interproscan/data" \
    --bind "$COURSEDIR" \
    --bind "$PROJECT_ROOT" \
    --bind "$FINALDIR/tmp":/temp \
    --pwd "$FINALDIR" \
    "$IPR_SIF" \
    /opt/interproscan/interproscan.sh \
        -appl pfam \
        --disable-precalc \
        -f TSV \
        --goterms \
        --iprlookup \
        --seqtype p \
        -i "$PROTEIN_FILE" \
        -o "output.iprscan.tsv"

echo "InterProScan complete. Output: output.iprscan.tsv"

# --- Step 2: Update GFF with InterProScan results ---
echo "Step 2: Updating GFF with InterProScan results..."

# FIX: Define output filename explicitly to avoid unbound variable errors
IPR_GFF_NAME="${PREFIX}.iprscan.gff"

apptainer exec --cleanenv \
    --env TMPDIR=/tmp \
    --bind "$FINALDIR/tmp":/tmp \
    --bind "$COURSEDIR" \
    --bind "$PROJECT_ROOT" \
    --pwd "$FINALDIR" \
    "$MAKER_SIF" \
    ipr_update_gff "$GFF_FILE" output.iprscan.tsv > "$IPR_GFF_NAME"

IPR_GFF="$IPR_GFF_NAME"
echo "Updated GFF created: $IPR_GFF"

# --- Step 3: Generate AED cumulative distribution ---
echo "Step 3: Generating AED distribution..."

AED_FILE="${PREFIX}.AED.txt"

apptainer exec --cleanenv \
    --env TMPDIR=/tmp \
    --bind "$FINALDIR/tmp":/tmp \
    --bind "$COURSEDIR" \
    --bind "$PROJECT_ROOT" \
    --pwd "$FINALDIR" \
    "$MAKER_SIF" \
    perl /usr/local/bin/AED_cdf_generator.pl -b 0.025 "$IPR_GFF" > "$AED_FILE"

echo "AED summary created: $AED_FILE"

# --- Step 4: Quality filter (AED < 1 and/or Pfam domain) ---
echo "Step 4: Filtering for quality (AED < 1 and/or Pfam)..."

QUALITY_GFF_NAME="${PREFIX}_iprscan_quality_filtered.gff"

apptainer exec --cleanenv \
    --env TMPDIR=/tmp \
    --bind "$FINALDIR/tmp":/tmp \
    --bind "$COURSEDIR" \
    --bind "$PROJECT_ROOT" \
    --pwd "$FINALDIR" \
    "$MAKER_SIF" \
    perl /usr/local/bin/quality_filter.pl -s "$IPR_GFF" > "$QUALITY_GFF_NAME"

QUALITY_GFF="$QUALITY_GFF_NAME"
echo "Quality filtered GFF created: $QUALITY_GFF"

# --- Step 5: Keep only gene / mRNA / CDS / exon / UTR features ---
echo "Step 5: Filtering for Gene, CDS, Exon, UTR, mRNA features..."

FILTERED_GFF="filtered.genes.renamed.gff3"

grep -P "\tgene\t|\tCDS\t|\texon\t|\tfive_prime_UTR\t|\tthree_prime_UTR\t|\tmRNA\t" \
    "$QUALITY_GFF" > "$FILTERED_GFF"

# Add GFF3 header
sed -i '1i##gff-version 3' "$FILTERED_GFF"

echo "Feature filtered GFF created: $FILTERED_GFF"
echo "Feature types present:"
cut -f3 "$FILTERED_GFF" | sort | uniq -c

# --- Step 6: Extract filtered protein and transcript sequences ---
echo "Step 6: Extracting protein and transcript sequences for filtered genes..."

# Collect the mRNA IDs from the filtered GFF
LIST_FILE="list.txt"
grep -P "\tmRNA\t" "$FILTERED_GFF" \
    | awk '{print $9}' \
    | cut -d';' -f1 \
    | sed 's/ID=//g' > "$LIST_FILE"

if [[ ! -s "$LIST_FILE" ]]; then
    echo "WARNING: No mRNA features found in the filtered GFF. Sequence extraction skipped."
else
    echo "Number of mRNA IDs to extract: $(wc -l < "$LIST_FILE")"

    # Proteins
    PROTEIN_FILTERED="${PROTEIN_FILE%.fasta}.filtered.fasta"
    apptainer exec --cleanenv \
        --bind "$COURSEDIR" \
        --bind "$PROJECT_ROOT" \
        --pwd "$FINALDIR" \
        "$ANALYSIS_SIF" \
        seqkit grep -f "$LIST_FILE" "$PROTEIN_FILE" -o "$PROTEIN_FILTERED"
    echo "Filtered proteins saved: $PROTEIN_FILTERED"

    # Transcripts
    TRANSCRIPT_FILE="${PREFIX}.transcripts.fasta"
    if [[ -f "$TRANSCRIPT_FILE" ]]; then
        TRANSCRIPT_FILTERED="${PREFIX}.transcripts.filtered.fasta"
        apptainer exec --cleanenv \
            --bind "$COURSEDIR" \
            --bind "$PROJECT_ROOT" \
            --pwd "$FINALDIR" \
            "$ANALYSIS_SIF" \
            seqkit grep -f "$LIST_FILE" "$TRANSCRIPT_FILE" -o "$TRANSCRIPT_FILTERED"
        echo "Filtered transcripts saved: $TRANSCRIPT_FILTERED"
    else
        echo "NOTE: $TRANSCRIPT_FILE not found - skipping transcript extraction."
    fi
fi

# --- Done ---
echo "=== Pipeline Complete ==="
echo "Final outputs in $FINALDIR:"
ls -lh "$FINALDIR"