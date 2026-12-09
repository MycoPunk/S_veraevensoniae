#!/bin/bash
#SBATCH --job-name=GT02_align
#SBATCH --account=fc_lofgrenlab1
#SBATCH --partition=savio4_htc
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=4:00:00
#SBATCH --output=logs/Genome_Tree_02_align.%j.log
# Submit from the project folder after Genome_Tree_01 finishes:  sbatch pipeline/phylogenomics/Genome_Tree_02_align_phyling.sh
##SBATCH --mail-user=YOUR_EMAIL@berkeley.edu   # to get emails: put your address here and delete one "#"


set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
[ -f config.txt ] || { echo "ERROR: submit from the project folder (needs config.txt)"; exit 1; }
source config.txt

module load python/3.11.6-gcc-11.4.0
module load parallel/20220522
module load bio/hmmer/3.4-gcc-11.4.0
unset PYTHONPATH PYTHONHOME

# PHYling reads config.txt as plain text (no $VARS, no blank lines),
# so, agian, we need to write a flat copy to scratch with every value already filled in.
{
  echo "# Generated from $PROJECT_DIR/config.txt on $(date) - do not edit"
  for k in PHYLING_DIR HMM_FOLDER HMM OUT PREFIX PEPDIR CDSDIR INPEPEXT INCDSEXT \
           ALLSEQNAME OUTPEPEXT OUTCDSEXT LISTFILE BESTHITEXT HMMSEARCH_CUTOFF \
           HMMSEARCH_OUTDIR ALN_OUTDIR LANGUAGE JOBCPU TOTALCPU QUEUEING; do
    if [ -n "${!k}" ]; then echo "$k=${!k}"; fi
  done
} > "$WORK_DIR/config.txt"
echo "PHYling config:"; cat "$WORK_DIR/config.txt"
cd "$WORK_DIR"
[ -s "$LISTFILE" ] || { echo "ERROR: $LISTFILE missing - did Genome_Tree_01 finish?"; exit 1; }

# ---- Step 1: combined protein file + index ------------------------------
# Rebuilt every run so it always matches the genomes currently in pep/
ESL=$(command -v esl-sfetch || echo "$HMMER_DIR/easel/miniapps/esl-sfetch")
echo "esl-sfetch: $ESL"
rm -f "$PEPDIR/$ALLSEQNAME" "$PEPDIR/$ALLSEQNAME.ssi"
cat "$PEPDIR"/*."$INPEPEXT" > "$PEPDIR/$ALLSEQNAME"
"$ESL" --index "$PEPDIR/$ALLSEQNAME"

# ---- Step 2: per-gene alignments ----------------------------------------
"$PHYLING_DIR/PHYling" aln

ALN_DIR="$ALN_OUTDIR/$HMM"
NALN=$(ls "$ALN_DIR"/*.aa.clipkit 2>/dev/null | wc -l)
if [ "$NALN" -eq 0 ]; then
  echo "ERROR: no trimmed alignments (*.aa.clipkit) in $WORK_DIR/$ALN_DIR - PHYling aln failed"; exit 1
fi
echo "Alignment step done: $NALN trimmed alignments in $ALN_DIR"

# ---- Step 3: combine into supermatrix + partition file ------------------
COUNT=$(wc -l < "$LISTFILE")
BASE="$PREFIX.${COUNT}_taxa.$HMM.aa"
PART="$BASE.partitions.txt"
bash "$PHYLING_DIR/bin/phyling-03-aln-combine.sh" -t aa -p "$PART"

for f in "$BASE.fasaln" "$PART"; do
  [ -s "$f" ] || { echo "ERROR: combine step did not make $f"; exit 1; }
done

# ---- Copy key outputs to the project ------------------------------------
mkdir -p "$RESULTS_DIR"
cp -v "$BASE.fasaln" "$PART" "$LISTFILE" "$RESULTS_DIR/"
echo "Done: supermatrix $BASE.fasaln ($COUNT taxa)"