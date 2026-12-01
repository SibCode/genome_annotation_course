#!/bin/bash
#SBATCH --job-name=GENESPACE_run
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --mem=96G
#SBATCH --time=03:00:00
#SBATCH --mail-user=simon.bertschinger@students.unibe.ch
#SBATCH --mail-type=fail,end
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail


# --- Paths ---
WORKDIR=/data/users/sbertschinger/genome_annotation_course
COURSEDIR=/data/courses/genome_annotation_resources/2026
FINALDIR="$WORKDIR/output/MAKER/final"
OUTDIR="$WORKDIR/output/comparisons"
GENESPACE_DIR="$OUTDIR/GENESPACE"

PREFIX="ALTAI05"
Accession="ALTAI05"

# COMPARISONS
OTHER1="Etna_2"
OTHER2="Est_0"
OTHER3="Kar_1"

# Input files
GENES="$FINALDIR/filtered.genes.renamed.gff3"
FILTERED_PROTEINS="$FINALDIR/assembly.all.maker.proteins.fasta.renamed.filtered.fasta"
GENESPACE_SIF="$COURSEDIR/containers/genespace_latest.sif"
ANALYSIS_SIF="$COURSEDIR/containers/Annotation_analysis_R4.4.sif"

# --- Guard clauses ---
for f in "$GENES" "$FILTERED_PROTEINS" "$GENESPACE_SIF"; do
    [[ -f "$f" ]] || { echo "ERROR: Missing $f"; exit 1; }
done
[[ -d "$COURSEDIR/data/Lian_et_al/GENESPACE/bed" ]] || { echo "ERROR: Lian_et_al data not found"; exit 1; }

# --- Setup ---
mkdir -p "$GENESPACE_DIR/bed" "$GENESPACE_DIR/peptide" "$GENESPACE_DIR/tmp" \
         "$OUTDIR/GENESPACE_R_tmp" "$WORKDIR/scripts"

echo "=== Step 1: Preparing input files for five genomes ==="

# ---------------------------------------------------------
# 1a. BED file for your accession (gene features, 0-based start)
# ---------------------------------------------------------
grep -P "\tgene\t" "$GENES" > "$GENESPACE_DIR/temp_genes.gff3"
awk 'BEGIN{OFS="\t"} {split($9,a,";"); split(a[1],b,"="); print $1, $4-1, $5, b[2]}' \
    "$GENESPACE_DIR/temp_genes.gff3" > "$GENESPACE_DIR/bed/${Accession}.bed"
echo "BED written: $Accession ($(wc -l < "$GENESPACE_DIR/bed/${Accession}.bed") genes)"

# ---------------------------------------------------------
# 1b. Longest-isoform proteins for your accession
#     Gene ID = full ID minus the -R[A-Z] transcript suffix.
#     Keep one longest record per gene (ties: first occurrence).
# ---------------------------------------------------------
LONGEST_PROTEINS="$FINALDIR/${PREFIX}.proteins.longest.fasta"
awk '/^>/ { if (seqlen > maxlen[g]) { longest[g]=seq }
      g=substr($0,2); sub(/-R[A-Z]*$/, "", g); seqlen=0; seq=""
      order[++n]=g; seen[g] || seen[g]=n; next }
    { seqlen+=length($0); seq=seq $0 }
    END { for (i=1;i<=n;i++) { g=order[i]; if (!(g in printed)) {
            print ">" g; l=longest[g]; for (j=1;j<=length(l);j+=60) print substr(l,j,60); printed[g]=1 } } }' \
    "$FILTERED_PROTEINS" > "$LONGEST_PROTEINS"
echo "Longest-isoform proteins: $(grep -c '^>' "$LONGEST_PROTEINS")"

# Align FASTA IDs to BED gene IDs (drop residual transcript suffixes + descriptions)
sed '/^>/s/ .*//' "$LONGEST_PROTEINS" | sed '/^>/s/-R[A-Z]*$//' \
    > "$GENESPACE_DIR/peptide/${Accession}.fa"

# ---------------------------------------------------------
# 1c. TAIR10 reference
# ---------------------------------------------------------
cp "$COURSEDIR/data/TAIR10.bed" "$GENESPACE_DIR/bed/TAIR10.bed"
cp "$COURSEDIR/data/TAIR10.fa"  "$GENESPACE_DIR/peptide/TAIR10.fa"

# ---------------------------------------------------------
# 1d. Three other accessions from Lian et al.
#     (BED starts already 0-based; underscores already used)
# ---------------------------------------------------------
for other in "$OTHER1" "$OTHER2" "$OTHER3"; do
    cp "$COURSEDIR/data/Lian_et_al/GENESPACE/bed/${other}.bed" \
       "$GENESPACE_DIR/bed/${other}.bed"
    cp "$COURSEDIR/data/Lian_et_al/GENESPACE/peptide/${other}.fa" \
       "$GENESPACE_DIR/peptide/${other}.fa"
    echo "Copied accession: $other"
done

# ---------------------------------------------------------
# 1e. Validate BED/FASTA ID consistency for every accession
# ---------------------------------------------------------
echo "=== Validating BED/FASTA ID consistency ==="
for bed in "$GENESPACE_DIR/bed/"*.bed; do
    acc=$(basename "$bed" .bed)
    fa="$GENESPACE_DIR/peptide/${acc}.fa"
    [[ -f "$fa" ]] || { echo "ERROR: missing $fa"; exit 1; }
    bed_ids=$(cut -f4 "$bed" | sort)
    fa_ids=$(grep '^>' "$fa" | sed 's/^>//' | sort)
    if [[ "$bed_ids" != "$fa_ids" ]]; then
        echo "WARNING: ID mismatch for $acc — checking counts only:"
        echo "  BED: $(echo "$bed_ids" | wc -l)  FASTA: $(echo "$fa_ids" | wc -l)"
        diff <(echo "$bed_ids") <(echo "$fa_ids") | head -5 || true
    else
        dup=$(echo "$fa_ids" | uniq -d | wc -l)
        echo "OK: $acc — IDs match, duplicates in FASTA: $dup"
    fi
done

# =========================================================
# Step 2: Write the GENESPACE R script
# =========================================================
echo "=== Step 2: Writing R script ==="
cat > "$WORKDIR/scripts/genespace_analysis.R" <<'EOF'
library(GENESPACE)
args <- commandArgs(trailingOnly = TRUE)
wd <- args[1]
gpar <- init_genespace(wd = wd, path2mcscanx = "/usr/local/bin", nCores = 20)
out <- run_genespace(gpar)
pangenome <- query_pangenes(out, bed = NULL, refGenome = "TAIR10",
                            transform = TRUE, showArrayMem = TRUE,
                            showNSOrtho = TRUE, maxMem2Show = Inf)
saveRDS(pangenome, file = file.path(wd, "pangenome_matrix.rds"))
EOF

# =========================================================
# Step 3: Run GENESPACE
# =========================================================
echo "=== Step 3: Running GENESPACE ==="
TMPDIR="$OUTDIR/GENESPACE_R_tmp"
cd "$WORKDIR"

apptainer exec --cleanenv \
    --bind /data --bind "$WORKDIR" \
    --bind "$TMPDIR":/temp --env TMPDIR=/temp --pwd "$WORKDIR" \
    "$GENESPACE_SIF" Rscript "$WORKDIR/scripts/genespace_analysis.R" "$GENESPACE_DIR"

echo "=== GENESPACE Complete ==="
ls -lh "$GENESPACE_DIR" | head -30
echo "Pangenome matrix:"
ls -lh "$GENESPACE_DIR/pangenome_matrix.rds" || true