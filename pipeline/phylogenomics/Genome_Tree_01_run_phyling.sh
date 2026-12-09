#!/bin/bash
#SBATCH --job-name=GT01_search
#SBATCH --account=fc_lofgrenlab1
#SBATCH --partition=savio4_htc
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8         
#SBATCH --time=5:00:00
#SBATCH --output=logs/Genome_Tree_01_search.%j.log
# Submit from the project folder:  sbatch pipeline/phylogenomics/Genome_Tree_01_run_phyling.sh
##SBATCH --mail-user=YOUR_EMAIL@berkeley.edu   # to get emails: put your address here and delete one "#"

set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
[ -f config.txt ] || { echo "ERROR: submit from the project folder (needs config.txt)"; exit 1; }
source config.txt

module load python/3.11.6-gcc-11.4.0
module load parallel/20220522
module load bio/hmmer/3.4-gcc-11.4.0
unset PYTHONPATH PYTHONHOME        # this it to keep conda from interfering
echo "python:    $(which python3)"
echo "hmmsearch: $(which hmmsearch)"

# PHYling reads config.txt as plain text (no $VARS, no blank lines),
# so we need to write a flat copy to scratch with every value already filled in (silly).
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

N=$(ls "$PEPDIR"/*."$INPEPEXT" 2>/dev/null | wc -l)
echo "Genomes in $WORK_DIR/$PEPDIR: $N"
[ "$N" -gt 0 ] || { echo "ERROR: no genomes linked - run the genome-linking step first"; exit 1; }

[ -n "$PREFIX" ] && rm -rf "aln/$PREFIX"   # this clears old alignments from any previous runs

"$PHYLING_DIR/PHYling" init
"$PHYLING_DIR/PHYling" search
echo "Done: search results in $WORK_DIR/$HMMSEARCH_OUTDIR"