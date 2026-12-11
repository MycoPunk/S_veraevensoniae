#!/bin/bash
#SBATCH --job-name=GT04_genetrees
#SBATCH --account=fc_lofgrenlab1
#SBATCH --partition=savio4_htc
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=72:00:00             # Savio max; if it times out, just resubmit - IQ-TREE resumes from its checkpoint
#SBATCH --output=logs/Genome_Tree_04_gene_trees.%j.log
# Submit from the project folder after Genome_Tree_02 finishes:  sbatch pipeline/phylogenomics/Genome_Tree_04_IQTree_gene_trees_with_UFBoot.sh
##SBATCH --mail-user=YOUR_EMAIL@berkeley.edu   # to get emails: put your address here and delete one "#"
##SBATCH --mail-type=END,FAIL
#
# IQ-TREE 3: one maximum-likelihood tree per marker gene (best model per gene,
# 1000 ultrafast bootstraps), for the same markers that went into the step-02 supermatrix.
# These gene trees are the input for Genome_Tree_05 (concordance factors + wASTRAL species tree).
# Needs only Genome_Tree_02 output, so it can run at the same time as Genome_Tree_03.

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
ALN="$WORK_DIR/$ALIGN_OUTDIR"
LIST="$WORK_DIR/concat/$NAME.markers.txt"         # markers kept in Genome_Tree_02
[ -s "$LIST" ] || { echo "ERROR: $LIST not found - did Genome_Tree_02 finish?"; exit 1; }

# Outputs go in their own folder; NOT cleared, so a resubmit resumes from the checkpoint
OUT="$WORK_DIR/gene_trees"
GENE_DIR="$OUT/alignments"                          # one trimmed alignment per gene
LOCI="$NAME.gene_trees"                             # output prefix for the gene trees
mkdir -p "$OUT"
cd "$OUT"

SEED=666   # set seed so that the run can be reproduced

# IQ-TREE reads every file in the folder, so copy only the kept markers,
# cutting headers to the taxon name (">Rhitru1 Rhitru1|818286|..." -> ">Rhitru1")
# so gene trees use the same names as the species tree.
rm -rf "$GENE_DIR"; mkdir -p "$GENE_DIR"
while IFS= read -r f || [ -n "$f" ]; do
  [ -z "$f" ] && continue
  g=$(basename "$f" .aa.mfa)
  sed 's/^>\([^|[:space:]]*\).*/>\1/' "$ALN/$f" > "$GENE_DIR/$g.fasta"
done < "$LIST"
NGENES=$(ls "$GENE_DIR" | wc -l)
NLIST=$(grep -c . "$LIST")
echo "Gene alignments: $NGENES (markers in step-02 list: $NLIST)"
[ "$NGENES" -eq "$NLIST" ] || { echo "ERROR: gene alignment count does not match the marker list"; exit 1; }

# Every taxon name in the gene alignments must be in SPECIES_LIST
tr -d '\r' < "$SLURM_SUBMIT_DIR/$SPECIES_LIST" | awk 'NF{print $1}' | sort -u > taxa_in_list.txt
grep -h '^>' "$GENE_DIR"/*.fasta | sed 's/^>//' | sort -u > taxa_in_genes.txt
EXTRA=$(comm -13 taxa_in_list.txt taxa_in_genes.txt)
[ -z "$EXTRA" ] || { echo "ERROR: names in gene alignments but not in $SPECIES_LIST:"; echo "$EXTRA"; exit 1; }
echo "Taxon names OK: $(wc -l < taxa_in_genes.txt) distinct (list has $NTAXA)"

# -S: one tree per alignment; -m MFP: best model per gene
# -B 1000: UFBoot per gene tree (wASTRAL uses these as weights)
# no --alrt: wASTRAL needs a single support value per branch
iqtree3 -S "$GENE_DIR" -m MFP -B 1000 \
        -T AUTO --threads-max "$SLURM_CPUS_PER_TASK" \
        --seed "$SEED" --prefix "$LOCI"

# ---- Copy key outputs to the project ------------------------------------
mkdir -p "$RESULTS_DIR" "$PROJECT_DIR/logs"
cp -v "$LOCI.treefile" "$RESULTS_DIR/"
[ -f "$LOCI.best_model.nex" ] && cp -v "$LOCI.best_model.nex" "$RESULTS_DIR/"
cp -v "$LOCI.log" "$PROJECT_DIR/logs/"
echo "Done: $(wc -l < "$LOCI.treefile") gene trees in $RESULTS_DIR/$LOCI.treefile"