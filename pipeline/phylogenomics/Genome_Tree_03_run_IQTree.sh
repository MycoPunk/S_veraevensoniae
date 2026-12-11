#!/bin/bash
#SBATCH --job-name=GT03_iqtree
#SBATCH --account=fc_lofgrenlab1
#SBATCH --partition=savio4_htc
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=72:00:00             # Savio max; if it times out, just resubmit - IQ-TREE resumes from its checkpoint
#SBATCH --output=logs/Genome_Tree_03_iqtree.%j.log
# Submit from the project folder after Genome_Tree_02 finishes
##SBATCH --mail-user=YOUR_EMAIL@berkeley.edu   # to get emails: put your address here and delete one "#"

# Partitioned maximum-likelihood species tree from the step-02 supermatrix with IQ-TREE 3.
# ModelFinder picks the best model per marker and merges similar partitions (BIC),
# then it runs 1000 ultrafast bootstraps (UFBoot) and 1000 SH-aLRT replicates to assign branch support values.

set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
[ -f config.txt ] || { echo "ERROR: submit from the project folder (needs config.txt)"; exit 1; }
source config.txt

module load iqtree/3.0.0
echo "iqtree: $(which iqtree3)"
iqtree3 --version | head -n 1 || true

# Same file names as Genome_Tree_02
NTAXA=$(tr -d '\r' < "$SPECIES_LIST" | awk 'NF' | wc -l)
OCC=$(awk -v f="$MIN_OCCUPANCY" 'BEGIN{print f*100}')
NAME="$PROJECT.${NTAXA}_taxa.$MARKERSET.occ$OCC"
ALN="$WORK_DIR/concat/$NAME.fa"
PART="$WORK_DIR/concat/$NAME.partitions.txt"
for f in "$ALN" "$PART"; do
  [ -s "$f" ] || { echo "ERROR: $f not found - did Genome_Tree_02 finish?"; exit 1; }
done
echo "Supermatrix: $ALN"
echo "Partitions:  $PART ($(grep -c . "$PART") markers)"

# Outputs go in their own folder; these are cleared, so a resubmit resumes from the checkpoint
OUT="$WORK_DIR/iqtree_species_tree"
mkdir -p "$OUT"
cd "$OUT"

SEED=666   # set seed so that the run can be reproduced

# Partitioned analysis: best model per marker, merging similar partitions.
# --rcluster 10 limits merge testing to the top 10% of candidates
iqtree3 -s "$ALN" -p "$PART" -m MFP+MERGE --rcluster 10 \
        -B 1000 --alrt 1000 \
        -T AUTO --threads-max "$SLURM_CPUS_PER_TASK" \
        --seed "$SEED" --prefix "$NAME"

# ---- Copy key outputs to the project ------------------------------------
mkdir -p "$RESULTS_DIR" "$PROJECT_DIR/logs"
cp -v "$NAME.treefile" "$NAME.iqtree" "$RESULTS_DIR/"
[ -f "$NAME.best_scheme.nex" ] && cp -v "$NAME.best_scheme.nex" "$RESULTS_DIR/"
cp -v "$NAME.log" "$PROJECT_DIR/logs/"
echo "Done: tree in $RESULTS_DIR/$NAME.treefile"