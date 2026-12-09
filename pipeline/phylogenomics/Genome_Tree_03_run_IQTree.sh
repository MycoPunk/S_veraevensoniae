#!/bin/bash
#SBATCH --job-name=GT03_iqtree
#SBATCH --account=fc_lofgrenlab1
#SBATCH --partition=savio4_htc      # was savio3; moved for savio3 reboot 2026-12-10 (per-core, 72h fits before savio4 reboot)
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=72:00:00             # note, this is the Savio max; if it times out, just resubmit - IQ-TREE resumes from checkpoint
#SBATCH --output=logs/Genome_Tree_03_iqtree.%j.log
# Submit from the project folder after Genome_Tree_02 finishes:  sbatch pipeline/phylogenomics/Genome_Tree_03_run_IQTree.sh
##SBATCH --mail-user=YOUR_EMAIL@berkeley.edu   # to get emails: put your address here and delete one "#"


set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
[ -f config.txt ] || { echo "ERROR: submit from the project folder (needs config.txt)"; exit 1; }
source config.txt

module load iqtree/3.0.0
echo "iqtree: $(which iqtree3)"

cd "$WORK_DIR"
COUNT=$(wc -l < "$LISTFILE")
BASE="$PREFIX.${COUNT}_taxa.$HMM.aa"
ALN="$BASE.fasaln"
PART="$BASE.partitions.txt"
for f in "$ALN" "$PART"; do
  [ -s "$f" ] || { echo "ERROR: $f not found in $WORK_DIR - did Genome_Tree_02 finish?"; exit 1; }
done

SEED=666   # set seed so that the run can be reproduced

# Partitioned analysis: best model per gene, merging similar partitions.
# --rcluster 10 limits merge testing to the top 10% of candidates
iqtree3 -s "$ALN" -p "$PART" -m MFP+MERGE --rcluster 10 \
        -B 1000 --alrt 1000 \
        -T AUTO --threads-max "$SLURM_CPUS_PER_TASK" \
        --seed "$SEED" --prefix "$BASE"

# ---- Copy key outputs to the project ------------------------------------
mkdir -p "$RESULTS_DIR" "$PROJECT_DIR/logs"
cp -v "$BASE.treefile" "$BASE.iqtree" "$RESULTS_DIR/"
[ -f "$BASE.best_scheme.nex" ] && cp -v "$BASE.best_scheme.nex" "$RESULTS_DIR/"
cp -v "$BASE.log" "$PROJECT_DIR/logs/"
echo "Done: tree in $RESULTS_DIR/$BASE.treefile"