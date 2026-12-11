#!/bin/bash
#SBATCH --job-name=GT05_concord
#SBATCH --account=fc_lofgrenlab1
#SBATCH --partition=savio4_htc
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=72:00:00             # Savio max; if it times out, just resubmit - finished parts are skipped/resumed
#SBATCH --output=logs/Genome_Tree_05_concordance_wastral.%j.log
# Submit from the project folder after both Genome_Tree_03 and Genome_Tree_04 finish
##SBATCH --mail-user=YOUR_EMAIL@berkeley.edu   # to get emails: put your address here and delete one "#"
##SBATCH --mail-type=END,FAIL

# (1: Gene concordance factors (gCF) and likelihood-based site concordance factors (sCFL, 100 quartets)
#     on the step-03 ML species tree, using the step-04 gene trees and the step-03 partition scheme.
# (2: Coalescent species tree from the step-04 gene trees with weighted ASTRAL (hybrid weighting by
#     branch support and length; -S = support values on a 0-100 scale, as IQ-TREE writes UFBoot).
# Works in WORK_DIR/concordance; trees and tables are copied to RESULTS_DIR, logs to logs/.

set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
[ -f config.txt ] || { echo "ERROR: submit from the project folder (needs config.txt)"; exit 1; }
source config.txt

module load iqtree/3.0.0
echo "iqtree: $(which iqtree3)"
iqtree3 --version | head -n 1 || true
WASTRAL="$ASTER_DIR/bin/wastral"
[ -x "$WASTRAL" ] || { echo "ERROR: wastral not found at $WASTRAL"; exit 1; }
echo "wastral: $("$WASTRAL" -h 2>&1 | grep -m1 '^Version' || true)"

# ---- Inputs from steps 02-04 (same NAME as those steps) ----
NTAXA=$(tr -d '\r' < "$SPECIES_LIST" | awk 'NF' | wc -l)
OCC=$(awk -v f="$MIN_OCCUPANCY" 'BEGIN{print f*100}')
NAME="$PROJECT.${NTAXA}_taxa.$MARKERSET.occ$OCC"
TREE="$WORK_DIR/iqtree_species_tree/$NAME.treefile"
SCHEME="$WORK_DIR/iqtree_species_tree/$NAME.best_scheme.nex"
ALN="$WORK_DIR/concat/$NAME.fa"
MARKERS="$WORK_DIR/concat/$NAME.markers.txt"
LOCI="$WORK_DIR/gene_trees/$NAME.gene_trees.treefile"
for f in "$TREE" "$SCHEME" "$ALN" "$MARKERS" "$LOCI"; do
  [ -s "$f" ] || { echo "ERROR: $f not found - did Genome_Tree_03 and 04 both finish?"; exit 1; }
done

# ---- Checks: one gene tree per marker; species tree tips match the genome list ----
NLOCI=$(grep -c . "$LOCI"); NMARK=$(grep -c . "$MARKERS")
echo "Gene trees: $NLOCI (markers: $NMARK)"
[ "$NLOCI" -eq "$NMARK" ] || { echo "ERROR: gene tree count does not match marker count"; exit 1; }
tr -d '\r' < "$SLURM_SUBMIT_DIR/$SPECIES_LIST" | awk 'NF{print $1}' | sort -u > "$WORK_DIR/taxa_in_list.txt"
grep -oE '[(,][^(),:;]+' "$TREE" | sed 's/^[(,]//' | sort -u > "$WORK_DIR/taxa_in_species_tree.txt"
if ! diff -q "$WORK_DIR/taxa_in_list.txt" "$WORK_DIR/taxa_in_species_tree.txt" > /dev/null; then
  echo "ERROR: species tree tips do not match $SPECIES_LIST (< list only, > tree only):"
  diff "$WORK_DIR/taxa_in_list.txt" "$WORK_DIR/taxa_in_species_tree.txt" || true
  exit 1
fi
echo "Species tree tips OK: $NTAXA"

OUT="$WORK_DIR/concordance"
mkdir -p "$OUT"; cd "$OUT"
SEED=666   # set seed so that the run can be reproduced
CONC="$NAME.concordance"

# ---- (1) gCF + sCFL on the ML species tree ----
if [ -s "$CONC.cf.tree" ]; then
  echo "Concordance factors already done ($CONC.cf.tree) - skipping"
else
  iqtree3 -te "$TREE" -s "$ALN" -p "$SCHEME" --gcf "$LOCI" --scfl 100 \
          -T AUTO --threads-max "$SLURM_CPUS_PER_TASK" \
          --seed "$SEED" --prefix "$CONC"
fi

# ---- (2) weighted ASTRAL species tree ----
"$WASTRAL" -S -u 2 --seed "$SEED" -t "$SLURM_CPUS_PER_TASK" \
           -o "$NAME.wastral.tre" "$LOCI" 2> "$NAME.wastral.log"
[ -s "$NAME.wastral.tre" ] || { echo "ERROR: wASTRAL produced no tree - see $OUT/$NAME.wastral.log"; tail -n 20 "$NAME.wastral.log"; exit 1; }

# ---- Copy outputs ----
mkdir -p "$RESULTS_DIR" "$PROJECT_DIR/logs"
for f in "$CONC".cf.*; do [ -e "$f" ] && cp -v "$f" "$RESULTS_DIR/"; done
cp -v "$NAME.wastral.tre" "$RESULTS_DIR/"
cp -v "$CONC.log" "$NAME.wastral.log" "$PROJECT_DIR/logs/"
echo "=== Done. In $RESULTS_DIR: ==="
for f in "$RESULTS_DIR/$NAME".concordance.cf.* "$RESULTS_DIR/$NAME.wastral.tre"; do echo "$(du -h "$f" | cut -f1)  $(basename "$f")"; done