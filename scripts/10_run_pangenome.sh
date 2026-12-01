#!/bin/bash
#SBATCH --job-name=Run_Pangenome
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --mail-user=simon.bertschinger@students.unibe.ch
#SBATCH --mail-type=fail,end
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail

# =========================================================
# Configuration
# =========================================================
WORKDIR=/data/users/sbertschinger/genome_annotation_course
COURSEDIR=/data/courses/genome_annotation_resources/2026
GENESPACE_DIR="$WORKDIR/output/comparisons/GENESPACE"
FOCAL_GENOME="ALTAI05"

ANALYSIS_SIF="$COURSEDIR/containers/Annotation_analysis_R4.4.sif"
TMPDIR="$WORKDIR/output/comparisons/Annotation_R_tmp"

# --- Guard clauses ---
[[ -d "$GENESPACE_DIR" ]] || { echo "ERROR: GENESPACE dir not found: $GENESPACE_DIR"; exit 1; }
[[ -f "$GENESPACE_DIR/pangenes/TAIR10_pangenes.txt.gz" ]] || \
    { echo "ERROR: Pangene table missing — did run_genespace complete?"; exit 1; }

# Locate the course R script (try both likely names/locations)
SRC_R=""
for candidate in "$COURSEDIR/scripts/process_pangenome.R" \
                 "$COURSEDIR"/scripts/*process_pangenome*.R; do
    if [[ -f "$candidate" ]]; then SRC_R="$candidate"; break; fi
done
[[ -n "$SRC_R" ]] || { echo "ERROR: process_pangenome.R not found in $COURSEDIR/scripts"; exit 1; }
echo "Using course R script: $SRC_R"

# --- Setup ---
mkdir -p "$TMPDIR" "$WORKDIR/scripts" "$GENESPACE_DIR/plots"
R_SCRIPT="$WORKDIR/scripts/process_pangenome.R"

# Copy the script and patch wd / focal_genome placeholders.
cp "$SRC_R" "$R_SCRIPT"
chmod u+w "$R_SCRIPT"

# Patch strategy: replace any existing wd <- / focal_genome <- assignments
sed -i "s|^wd <-.*|wd <- \"${GENESPACE_DIR}\"|" "$R_SCRIPT"
sed -i "s|^focal_genome <-.*|focal_genome <- \"${FOCAL_GENOME}\"|" "$R_SCRIPT"

echo "=== Patched settings ==="
grep -nE '^wd <-|^focal_genome <-' "$R_SCRIPT" || \
    { echo "WARNING: could not verify patched lines — please check $R_SCRIPT manually"; }

# =========================================================
# Run Steps 4 + 5 (presence-frequency and copy-variable core analysis)
# =========================================================
echo "=== Running pangenome processing (Steps 4 & 5) ==="
cd "$WORKDIR"

apptainer exec --cleanenv \
    --bind /data --bind "$WORKDIR" \
    --bind "$TMPDIR":/temp --env TMPDIR=/temp --pwd "$WORKDIR" \
    "$ANALYSIS_SIF" Rscript "$R_SCRIPT"

# --- Done ---
echo "=== Pangenome Processing Complete ==="
echo "Outputs in $GENESPACE_DIR:"
ls -lh "$GENESPACE_DIR/plots" 2>/dev/null || true
ls -lh "$GENESPACE_DIR"/core_summary* 2>/dev/null || true