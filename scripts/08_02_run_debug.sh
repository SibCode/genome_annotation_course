#!/bin/bash
#SBATCH --job-name=Debug_Blastp
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --mail-user=simon.bertschinger@students.unibe.ch
#SBATCH --mail-type=fail,end
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -uo pipefail   # no -e: we WANT to see each failure individually

WORKDIR=/data/users/sbertschinger/genome_annotation_course
COURSEDIR=/data/courses/genome_annotation_resources/2026
FINALDIR="$WORKDIR/output/MAKER/final"
OUTDIR="$WORKDIR/output/comparisons"
MAKER_SIF="$COURSEDIR/containers/MAKER_3.01.03.sif"
UNIPROT="$COURSEDIR/data/uniprot_viridiplantae_reviewed.fa"
FULL_GFF="$FINALDIR/ALTAI05.iprscan.gff"
BESTHITS="$OUTDIR/blastp_uniprot.besthits.tsv"
DBG="$OUTDIR/debug"
mkdir -p "$DBG/tmp"
cd "$DBG"

run_mfg () {  # helper: maker_functional_gff with fixed bindings
    apptainer exec --cleanenv --env TMPDIR=/tmp \
        --bind /data --bind "$DBG" --bind "$DBG/tmp":/tmp \
        --pwd "$DBG" "$MAKER_SIF" maker_functional_gff "$@"
}

echo "############ 1. SOURCE CODE AROUND LINE 58 ############"
apptainer exec --cleanenv --bind /data "$MAKER_SIF" \
    nl -ba /usr/local/bin/maker_functional_gff | sed -n '30,80p'

echo "############ 2. ALL open() CALLS / INPUT HANDLING ############"
apptainer exec --cleanenv --bind /data "$MAKER_SIF" \
    grep -n -E 'open|IN|strict|HashRef|%hash|->\{' /usr/local/bin/maker_functional_gff | head -40

echo "############ 3. FIRST LINES OF EACH INPUT AS SEEN BY THE SCRIPT ############"
echo "--- besthits head ---"; head -3 "$BESTHITS" | cat -A | head -3
echo "--- uniprot headers ---"; grep -m3 '^>' "$UNIPROT"
echo "--- gff first non-comment lines, col9 ---"
grep -v '^#' "$FULL_GFF" | head -5 | cut -f3,9

echo "############ 4. TEST A: mini GFF (first 5000 lines) as-is ############"
head -5000 "$FULL_GFF" > mini_raw.gff
run_mfg "$UNIPROT" "$BESTHITS" mini_raw.gff > testA.gff3 2> testA.err
echo "exit=$? ; stderr:"; cat testA.err; ls -lh testA.gff3

echo "############ 5. TEST B: mRNA lines ONLY (strip all other features) ############"
grep -P '\tmRNA\t' "$FULL_GFF" | head -200 > mini_mRNA.gff
run_mfg "$UNIPROT" "$BESTHITS" mini_mRNA.gff > testB.gff3 2> testB.err
echo "exit=$? ; stderr:"; cat testB.err; ls -lh testB.gff3

echo "############ 6. TEST C: empty besthits file (isolate DB-hash construction) ############"
: > empty.tsv
run_mfg "$UNIPROT" empty.tsv mini_mRNA.gff > testC.gff3 2> testC.err
echo "exit=$? ; stderr:"; cat testC.err; ls -lh testC.gff3

echo "############ 7. TEST D: TAIR10 db instead of UniProt ############"
run_mfg "$COURSEDIR/data/TAIR10_pep_20110103_representative_gene_model" \
    "$OUTDIR/blastp_TAIR10.besthits.tsv" mini_mRNA.gff > testD.gff3 2> testD.err
echo "exit=$? ; stderr:"; cat testD.err; ls -lh testD.gff3

echo "############ 8. DID maker_functional_fasta SUCCEED EARLIER? ############"
ls -lh "$OUTDIR/maker_proteins.filtered.Uniprot.fasta" 2>/dev/null && \
    head -1 "$OUTDIR/maker_proteins.filtered.Uniprot.fasta"

echo "############ DONE — paste this whole log ############"