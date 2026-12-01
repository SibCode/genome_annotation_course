#!/bin/bash
#SBATCH --job-name=Rebuild_Maker
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --mail-user=simon.bertschinger@students.unibe.ch
#SBATCH --mail-type=fail,end
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail

WORKDIR=/data/users/sbertschinger/genome_annotation_course
COURSEDIR=/data/courses/genome_annotation_resources/2026
OUTDIR="$WORKDIR/output/MAKER"
FINALDIR="$OUTDIR/final"
MAKER_SIF="$COURSEDIR/containers/MAKER_3.01.03.sif"
IPR_SIF="$COURSEDIR/containers/InterProScan_5.70.sif"
UNIPROT="$COURSEDIR/data/uniprot_viridiplantae_reviewed.fa"
OUT2="$WORKDIR/output/comparisons"

mkdir -p "$FINALDIR/tmp_rebuild" "$OUT2/tmp"
cd "$FINALDIR"

mk () {  # MAKER container helper
    apptainer exec --cleanenv --env TMPDIR=/tmp \
        --bind /data --bind "$WORKDIR" --bind "$FINALDIR/tmp_rebuild":/tmp \
        --pwd "$FINALDIR" "$MAKER_SIF" "$@"
}

# --- 1. Standard-named copies from the merge outputs (untouched originals) ---
cp "$OUTDIR/assembly.all.maker.noseq.gff"     assembly.all.maker.noseq.gff.renamed.gff
cp "$OUTDIR/assembly.all.maker.proteins.fasta" assembly.all.maker.proteins.fasta.renamed.fasta

# --- 2. Rename IDs, WITH VERIFICATION this time ---
mk maker_map_ids --prefix ALTAI --justify 7 assembly.all.maker.noseq.gff.renamed.gff > id.map
[[ -s id.map ]] || { echo "FATAL: id.map empty — mapping failed"; exit 1; }
echo "id.map entries: $(wc -l < id.map)"

mk map_gff_ids   id.map assembly.all.maker.noseq.gff.renamed.gff
mk map_fasta_ids id.map assembly.all.maker.proteins.fasta.renamed.fasta

# Verify renaming actually happened
echo "First gene ID after mapping:"
grep -m1 -P "\tgene\t" assembly.all.maker.noseq.gff.renamed.gff | grep -o 'ID=[^;]*'
grep -m1 'ID=ALTAI' assembly.all.maker.noseq.gff.renamed.gff >/dev/null \
    || { echo "FATAL: renaming produced no ALTAI IDs"; exit 1; }

# --- 3. InterProScan (reuse existing TSV if present, it is expensive) ---
if [[ -s output.iprscan.tsv ]]; then
    echo "Reusing existing output.iprscan.tsv"
else
    apptainer exec --cleanenv \
        --bind "$COURSEDIR/data/interproscan-5.70-102.0/data:/opt/interproscan/data" \
        --bind "$COURSEDIR" --bind "$WORKDIR" --bind "$FINALDIR/tmp_rebuild":/temp \
        --pwd "$FINALDIR" "$IPR_SIF" \
        /opt/interproscan/interproscan.sh \
        -appl pfam --disable-precalc -f TSV --goterms --iprlookup --seqtype p \
        -i assembly.all.maker.proteins.fasta.renamed.fasta -o output.iprscan.tsv
fi

# --- 4. Update GFF with IPR, quality filter, feature filter (course recipe) ---
mk ipr_update_gff assembly.all.maker.noseq.gff.renamed.gff output.iprscan.tsv \
    > assembly.all.maker.noseq.gff.renamed.iprscan.gff

mk perl /usr/local/bin/quality_filter.pl -s assembly.all.maker.noseq.gff.renamed.iprscan.gff \
    > assembly.all.maker.noseq.gff_iprscan_quality_filtered.gff

grep -P "\tgene\t|\tCDS\t|\texon\t|\tfive_prime_UTR\t|\tthree_prime_UTR\t|\tmRNA\t" \
    assembly.all.maker.noseq.gff_iprscan_quality_filtered.gff > filtered.genes.renamed.gff3
sed -i '1i##gff-version 3' filtered.genes.renamed.gff3

# --- 5. THE STEP THAT USED TO CRASH — now on course-standard input ---
echo "=== maker_functional_gff on course-standard filtered GFF ==="
mk maker_functional_gff "$UNIPROT" "$OUT2/blastp_uniprot.besthits.tsv" filtered.genes.renamed.gff3 \
    > "$OUT2/filtered.genes.Uniprot.gff3"

echo "Notes added: $(grep -c 'Note=' "$OUT2/filtered.genes.Uniprot.gff3" || true)"
echo "Named functions: $(grep 'Note=' "$OUT2/filtered.genes.Uniprot.gff3" | grep -vc 'unknown function' || true)"

# --- 6. Regenerate downstream artifacts with the new IDs ---
mk perl /usr/local/bin/AED_cdf_generator.pl -b 0.025 assembly.all.maker.noseq.gff.renamed.gff \
    > ALTAI.AED.txt

# Filtered protein/transcript FASTAs keyed to the new IDs
grep -P "\tmRNA\t" filtered.genes.renamed.gff3 | awk '{print $9}' | cut -d';' -f1 | sed 's/ID=//g' > list.txt
ANALYSIS_SIF="$COURSEDIR/containers/Annotation_analysis_R4.4.sif"
apptainer exec --cleanenv --bind "$COURSEDIR" --bind "$WORKDIR" --pwd "$FINALDIR" \
    "$ANALYSIS_SIF" seqkit grep -f list.txt assembly.all.maker.proteins.fasta.renamed.fasta \
    -o assembly.all.maker.proteins.fasta.renamed.filtered.fasta

echo "=== Done. New canonical files in $FINALDIR ==="
ls -lh filtered.genes.renamed.gff3 list.txt ALTAI.AED.txt \
       assembly.all.maker.proteins.fasta.renamed.filtered.fasta