#!/bin/bash
#SBATCH --job-name=GT05_concord
#SBATCH --account=fc_lofgrenlab1
#SBATCH --partition=savio4_htc
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=24:00:00
#SBATCH --output=logs/Genome_Tree_05_concordance_wastral.%j.log
# Submit from the project folder after Genome_Tree_03 AND Genome_Tree_04 finish:  sbatch pipeline/phylogenomics/Genome_Tree_05_IQTree_concordance_factors_and_wASTRAL_species_tree.sh
##SBATCH --mail-user=YOUR_EMAIL@berkeley.edu   # to get emails: put your address here and delete one "#"
##SBATCH --mail-type=END,FAIL
#
# 1) IQ-TREE 3: gene concordance (gCF) and likelihood-based site concordance (sCFL)
#    on the Genome_Tree_03 tree - % of genes / sites that support each branch.
# 2) wASTRAL (ASTER): coalescent species tree from the Genome_Tree_04 gene trees,
#    weighted by their bootstrap support - a cross-check of the concatenated tree.

set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
[ -f config.txt ] || { echo "ERROR: submit from the project folder (needs config.txt)"; exit 1; }
source config.txt

module load iqtree/3.0.0
WASTRAL="${ASTER_DIR:-$PROGRAMS_DIR/ASTER}/bin/wastral"
[ -x "$WASTRAL" ] || { echo "ERROR: wastral not found at $WASTRAL"; exit 1; }
echo "iqtree:  $(which iqtree3)"
echo "wastral: $WASTRAL ($("$WASTRAL" -h 2>&1 | grep -m1 Version))"

cd "$WORK_DIR"
COUNT=$(wc -l < "$LISTFILE")
BASE="$PREFIX.${COUNT}_taxa.$HMM.aa"
TREE="$BASE.treefile"              # from Genome_Tree_03
ALN="$BASE.fasaln"                 # from Genome_Tree_02
SCHEME="$BASE.best_scheme.nex"     # partitions + models chosen in Genome_Tree_03
LOCI="$PREFIX.loci.treefile"       # from Genome_Tree_04
CONC="$PREFIX.concordance"
SEED=666

for f in "$TREE" "$ALN" "$SCHEME" "$LOCI"; do
  [ -s "$f" ] || { echo "ERROR: $f not found in $WORK_DIR - did Genome_Tree_03 and _04 finish?"; exit 1; }
done

# Every taxon in the gene trees must also be in the species tree
taxa() { grep -oE '[(,][A-Za-z][A-Za-z0-9_.-]*' "$1" | tr -d '(,' | sort -u; }
EXTRA=$(comm -13 <(taxa "$TREE") <(taxa "$LOCI"))
[ -z "$EXTRA" ] || { echo "ERROR: names in gene trees but not in species tree:"; echo "$EXTRA"; exit 1; }
echo "Taxon names match ($(taxa "$TREE" | wc -l) taxa)"

# ---- 1. Concordance factors (models fixed from Genome_Tree_03, no re-testing) ----
iqtree3 -te "$TREE" -s "$ALN" -p "$SCHEME" \
        --gcf "$LOCI" --scfl 100 \
        -T AUTO --threads-max "$SLURM_CPUS_PER_TASK" \
        --seed "$SEED" --prefix "$CONC"

# ---- 2. wASTRAL species tree ----
# -S: support values are bootstraps (0-100); --mode 1 (default) weights by support + branch length
# -u 2: detailed branch annotation (local posterior + quartet support q1/q2/q3)
"$WASTRAL" -S -u 2 --seed "$SEED" -t "$SLURM_CPUS_PER_TASK" \
           -i "$LOCI" -o "$PREFIX.wastral.tre" 2> "$PREFIX.wastral.log"

# ---- Copy key outputs to the project ----
mkdir -p "$RESULTS_DIR" "$PROJECT_DIR/logs"
cp -v "$CONC".cf.* "$PREFIX.wastral.tre" "$RESULTS_DIR/"
cp -v "$CONC.log" "$PREFIX.wastral.log" "$PROJECT_DIR/logs/"
echo "Done: concordance tree $CONC.cf.tree, species tree $PREFIX.wastral.tre"
