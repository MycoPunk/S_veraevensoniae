#!/bin/bash
#SBATCH --job-name=GT04_genetrees
#SBATCH --account=fc_lofgrenlab1
#SBATCH --partition=savio4_htc
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=24:00:00
#SBATCH --output=logs/Genome_Tree_04_gene_trees.%j.log
# Submit from the project folder after Genome_Tree_02 finishes:  sbatch pipeline/phylogenomics/Genome_Tree_04_IQTree_gene_trees_with_UFBoot.sh
##SBATCH --mail-user=YOUR_EMAIL@berkeley.edu   # to get emails: put your address here and delete one "#"
##SBATCH --mail-type=END,FAIL
#
# IQ-TREE 3: one maximum-likelihood tree per marker gene (best model per gene,
# 1000 ultrafast bootstraps). These gene trees are the input for Genome_Tree_05
# (concordance factors + wASTRAL species tree). Needs only Genome_Tree_02 output,
# so it can run at the same time as Genome_Tree_03.

set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
[ -f config.txt ] || { echo "ERROR: submit from the project folder (needs config.txt)"; exit 1; }
source config.txt

module load iqtree/3.0.0
echo "iqtree: $(which iqtree3)"

cd "$WORK_DIR"
ALN_DIR="$ALN_OUTDIR/$HMM"
GENE_DIR=gene_alignments       # clean folder: one trimmed alignment per gene
LOCI="$PREFIX.loci"            # output prefix for the gene trees
SEED=666

N=$(ls "$ALN_DIR"/*.aa.clipkit 2>/dev/null | wc -l)
[ "$N" -gt 0 ] || { echo "ERROR: no *.aa.clipkit in $WORK_DIR/$ALN_DIR - did Genome_Tree_02 finish?"; exit 1; }

# IQ-TREE reads every file in the folder, so copy only the trimmed alignments,
# cutting headers to the taxon name (">Suigr1|123" -> ">Suigr1") so gene trees
# use the same names as the species tree.
rm -rf "$GENE_DIR"; mkdir -p "$GENE_DIR"
for f in "$ALN_DIR"/*.aa.clipkit; do
  g=$(basename "$f" .aa.clipkit)
  sed 's/^>\([^|[:space:]]*\).*/>\1/' "$f" > "$GENE_DIR/$g.fasta"
done
echo "Gene alignments: $(ls "$GENE_DIR" | wc -l)"
echo "Distinct taxon names across genes: $(grep -h '^>' "$GENE_DIR"/*.fasta | sort -u | wc -l)  (expect <= $(wc -l < "$LISTFILE"))"
echo "Example names: $(grep -h '^>' "$GENE_DIR"/*.fasta | sort -u | head -3 | tr '\n' ' ')"

# -S: one tree per alignment; -m MFP: best model per gene
# -B 1000: UFBoot per gene tree (wASTRAL uses these as weights)
# no --alrt: wASTRAL needs a single support value per branch
iqtree3 -S "$GENE_DIR" -m MFP -B 1000 \
        -T AUTO --threads-max "$SLURM_CPUS_PER_TASK" \
        --seed "$SEED" --prefix "$LOCI"

mkdir -p "$RESULTS_DIR" "$PROJECT_DIR/logs"
cp -v "$LOCI.treefile" "$RESULTS_DIR/"
cp -v "$LOCI.log" "$PROJECT_DIR/logs/"
echo "Done: $(wc -l < "$LOCI.treefile") gene trees in $RESULTS_DIR/$LOCI.treefile"
