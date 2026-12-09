# *Suillus veraēvensoniana* sp. nov. phylogenomics

Code used for the formal description of *Suillus veraēvensoniana*, a new
ectomycorrhizal species from the Southern Rocky Mountains, Colorado, USA. Here we use a draft genome, sequenced through a International
*Suillus* Consortium collaboration with the Joint Genome Institute, to place it within a
genome-scale phylogeny.

## Pipeline

Scripts in `pipeline/phylogenomics/` were run in order from the project folder with
`sbatch` on UC Berkeley's Savio cluster. Settings and paths come from `config.txt`, and the
taxa come from `lists/genomes.txt` (37 genomes).

| Step | Script | What it does |
|---|---|---|
| 01 | `Genome_Tree_01_run_phyling.sh` | Searches each predicted proteome for the fungi_odb10 BUSCO marker genes with PHYling + HMMER. |
| 02 | `Genome_Tree_02_align_phyling.sh` | Aligns each marker (hmmalign), trims it with ClipKIT (gappy mode) and concatenates the 689 genes into a supermatrix plus a partition file. |
| 03 | `Genome_Tree_03_run_IQTree.sh` | Builds the partitioned maximum-likelihood species tree in IQ-TREE 3 (ModelFinder with partition merging; 1000 ultrafast bootstraps and 1000 SH-aLRT). |
| 04 | `Genome_Tree_04_IQTree_gene_trees_with_UFBoot.sh` | Builds a separate maximum-likelihood tree for each of the 689 genes in IQ-TREE 3 (best-fit model per gene; 1000 ultrafast bootstraps). |
| 05 | `Genome_Tree_05_IQTree_concordance_factors_and_wASTRAL_species_tree.sh` | Measures gene and site concordance factors (gCF, likelihood-based sCF) on the step-03 tree in IQ-TREE 3, and infers a coalescent species tree from the step-04 gene trees with wASTRAL (ASTER). |

Steps 03 and 04 can run concurrently. Step 05 needs both to have finished.

## Repository contents

- `config.txt`: project settings and paths (Savio-specific; edit these before running elsewhere)
- `lists/genomes.txt`: the 37 taxa included
- `pipeline/phylogenomics/`: the pipeline scripts
- `results/`: the concatenated alignment (`*.fasaln`), the partition file, and the trees and concordance outputs

Proteome data was procured from JGI's MycoCosm

## Software

PHYling (unified), HMMER 3.4, ClipKIT 2.14.0, IQ-TREE 3.0.0, ASTER/wASTRAL v1.25.4.8, Python 3.11.6


