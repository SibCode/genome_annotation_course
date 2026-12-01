#!/bin/bash
#SBATCH --job-name=Run_Blastp
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --mem=16G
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
PATCH_DIR="$OUTDIR/patched_scripts"

# --- Inputs ---
PROTEINS="$FINALDIR/assembly.all.maker.proteins.fasta.renamed.filtered.fasta"
GENES="$FINALDIR/filtered.genes.renamed.gff3"
UNIPROT="$COURSEDIR/data/uniprot_viridiplantae_reviewed.fa"
TAIR10="$COURSEDIR/data/TAIR10_pep_20110103_representative_gene_model"
MAKER_SIF="$COURSEDIR/containers/MAKER_3.01.03.sif"

# --- Guard clauses ---
for f in "$PROTEINS" "$GENES" "$UNIPROT" "$TAIR10"; do
    if [[ ! -f "$f" ]]; then
        echo "ERROR: Required file not found: $f"
        exit 1
    fi
done

# --- Setup ---
mkdir -p "$OUTDIR/tmp" "$PATCH_DIR"
cd "$OUTDIR"
module load BLAST+/2.15.0-gompi-2021a

# Sanity check: fresh IDs present in the protein FASTA
if ! grep -q '^>ALTAI' "$PROTEINS"; then
    echo "ERROR: protein FASTA headers do not start with ALTAI — wrong input?"
    exit 1
fi

echo "=== Starting BLASTP searches (UniProt + TAIR10 in parallel, 10 CPUs each) ==="

blastp -query "$PROTEINS" -db "$UNIPROT" -num_threads 10 -outfmt 6 \
    -evalue 1e-5 -max_target_seqs 10 -out "$OUTDIR/blastp_uniprot.tsv" &
uniprot_job=$!

blastp -query "$PROTEINS" -db "$TAIR10" -num_threads 10 -outfmt 6 \
    -evalue 1e-5 -max_target_seqs 10 -out "$OUTDIR/blastp_TAIR10.tsv" &
tair_job=$!

wait "$uniprot_job"
wait "$tair_job"

echo "BLASTP searches complete."

# --- Best-hit tables (must be non-empty) ---
for reference in uniprot TAIR10; do
    sort -k1,1 -k12,12gr -k11,11g "$OUTDIR/blastp_${reference}.tsv" | \
        awk -F '\t' '!seen[$1]++' > "$OUTDIR/blastp_${reference}.besthits.tsv"
    n=$(wc -l < "$OUTDIR/blastp_${reference}.besthits.tsv")
    echo "Best-hit entries (${reference}): $n"
    if (( n == 0 )); then
        echo "ERROR: besthits table empty for ${reference} — check BLASTP output."
        exit 1
    fi
done

# =========================================================
# NEW: patched maker_functional_gff
#
# Root cause of the line-58 crash: parse_blast stores the empty
# string ('') for any best-hit whose subject ID was not parsed from
# the UniProt FASTA (header regexes fail -> "Can't parse details"
# warning). The main loop then dereferences '' as a HASH.
#
# Fix: replace both occurrences of
#     $blast{...} = $fasta{$sid} || '';
# with a fallback that never yields a bare string:
#     $fasta{$sid} // { note => q(), name => q() };
# =========================================================
echo "=== Preparing patched maker_functional_gff ==="

PATCHED="$PATCH_DIR/maker_functional_gff.patched"
apptainer exec --cleanenv --bind /data --bind "$PATCH_DIR" --pwd "$PATCH_DIR" \
    "$MAKER_SIF" cp /usr/local/bin/maker_functional_gff maker_functional_gff.orig

# Shell quoting note: the pattern contains two single quotes (''), hence
# the '\'' escapes. Replacement uses q() for empty strings to avoid quotes.
sed -i 's@\$fasta{\$sid} || '\'''\'';@\$fasta{\$sid} // { note => q(), name => q() };@g' \
    "$PATCH_DIR/maker_functional_gff.orig"
mv "$PATCH_DIR/maker_functional_gff.orig" "$PATCHED"

# Verify the patch landed on BOTH assignment sites
npatched=$(grep -c 'note => q()' "$PATCHED" || true)
echo "Patched assignment lines found: $npatched"
if (( npatched < 2 )); then
    echo "ERROR: expected 2 patched lines, aborting — inspect $PATCH_DIR/maker_functional_gff.orig"
    exit 1
fi

# --- Add UniProt functions to copies of filtered proteins and gene annotations ---
echo "Adding UniProt functional annotations..."

apptainer exec --cleanenv --env TMPDIR=/tmp \
    --bind /data --bind "$WORKDIR" --bind "$OUTDIR/tmp":/tmp \
    --pwd "$OUTDIR" "$MAKER_SIF" \
    maker_functional_fasta "$UNIPROT" "$OUTDIR/blastp_uniprot.besthits.tsv" "$PROTEINS" \
    > "$OUTDIR/assembly.all.maker.proteins.filtered.Uniprot.fasta"

# Run the PATCHED gff script via perl (invoked explicitly, mounted via /data)
apptainer exec --cleanenv --env TMPDIR=/tmp \
    --bind /data --bind "$WORKDIR" --bind "$OUTDIR/tmp":/tmp \
    --pwd "$OUTDIR" "$MAKER_SIF" \
    perl "$PATCHED" "$UNIPROT" "$OUTDIR/blastp_uniprot.besthits.tsv" "$GENES" \
    > "$OUTDIR/filtered.genes.Uniprot.gff3"

# Grep filtered gene features (no-op safeguard, keeps filenames consistent)
grep -P "\tgene\t|\tCDS\t|\texon\t|\tfive_prime_UTR\t|\tthree_prime_UTR\t|\tmRNA\t" \
    "$OUTDIR/filtered.genes.Uniprot.gff3" > "$OUTDIR/filtered.genes.renamed.Uniprot.gff3"
sed -i '1i##gff-version 3' "$OUTDIR/filtered.genes.renamed.Uniprot.gff3"

# --- Verify annotation actually landed this time ---
notes=$(grep -c 'Note=' "$OUTDIR/filtered.genes.renamed.Uniprot.gff3" || true)
named=$(grep 'Note=' "$OUTDIR/filtered.genes.renamed.Uniprot.gff3" | grep -vc 'unknown function' || true)
echo "Notes added: $notes"
echo "Named functions: $named"
if (( named == 0 )); then
    echo "WARNING: no named functions found — besthits IDs likely do not match GFF mRNA IDs."
    head -2 "$OUTDIR/blastp_uniprot.besthits.tsv"
    grep -m1 -P "\tmRNA\t" "$GENES" | cut -f9
fi

# --- Done ---
echo "=== Pipeline Complete ==="
ls -lh "$OUTDIR"