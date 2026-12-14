# *Suillus veraevensoniae* sp. nov. phylogenomics

Code used for the formal description of *Suillus veraevensoniae*, a new
ectomycorrhizal species from the Southern Rocky Mountains, Colorado, USA. Here we use a draft genome, sequenced through an International
*Suillus* Consortium collaboration with the Joint Genome Institute, to place it within a
genome-scale phylogeny and reconstruct the evolution of host association.

## Pipeline

Scripts in `pipeline/phylogenomics/` were run in order from the project folder with
`sbatch` on UC Berkeley's Savio cluster. Settings and paths come from `config.txt`, and the
taxa come from `lists/genomes.txt` (36 genomes).

| Step | Script |
|---|---|
| 01 | `Genome_Tree_01_phyling_align.sh`<br>Searches each predicted proteome for the boletales_odb12.2 BUSCO marker genes with Phyling (pyhmmer, BUSCO bitscore cutoffs), aligns each marker (hmmalign) and trims it with ClipKIT (gappy mode). |
| 02 | `Genome_Tree_02_phykit_concatenate.sh`<br>Keeps markers present in at least 80% of taxa and concatenates the 3,808 genes into a supermatrix plus a partition file with PhyKIT; also reports missing markers per taxon. |
| 03 | `Genome_Tree_03_run_IQTree.sh`<br>Builds the partitioned, concatenated maximum-likelihood tree in IQ-TREE 3 (ModelFinder with partition merging; 1000 ultrafast bootstraps and 1000 SH-aLRT). |
| 04 | `Genome_Tree_04_IQTree_gene_trees_with_UFBoot.sh`<br>Builds a separate maximum-likelihood tree for each of the 3,808 genes in IQ-TREE 3 (best-fit model per gene; 1000 ultrafast bootstraps). |
| 05 | `Genome_Tree_05_IQTree_concordance_factors_and_wASTRAL_species_tree.sh`<br>Measures gene concordance factors (gCF, from the step-04 gene trees) and likelihood-based site concordance factors (sCFL, 100 quartets per branch) on the step-03 tree in IQ-TREE 3. These are two separate IQ-TREE runs, because IQ-TREE 3 does not allow `--gcf` and `--scfl` together. Also infers a coalescent species tree from the step-04 gene trees with wASTRAL (ASTER). |

Steps 03 and 04 can run concurrently. Step 05 needs both to have finished.

## Ancestral host reconstruction

`scripts/ASR.R` was run locally in R after the pipeline. It roots the concatenated tree on
*Rhizopogon truncatus*, compares equal-rates, symmetric and all-rates-different Mk models of
host association (phytools `fitMk`, AIC weights), reconstructs ancestral hosts under the
best model (equal rates; ape `ace`), and plots the tree with host probabilities at each node
(Fig. 3). It also plots the concatenated tree against the wASTRAL tree (Fig. S1).

Inputs (the script reads them from the R working directory):

- `data/Suillus_trait_states_IQ_36taxa.csv`: host state for each taxon, plus the concatenated tree
- `results/S_veraevensoniae.wastral_q1.tre`: the wASTRAL tree with only the q1 quartet support kept as node labels (made from the `.wastral.tre` output of step 05)

The figure PDFs are not tracked.

## Repository contents

- `config.txt`: project settings and paths
- `lists/genomes.txt`: the 36 taxa included
- `pipeline/phylogenomics/`: the pipeline scripts
- `scripts/ASR.R`: ancestral host reconstruction and figures
- `data/Suillus_trait_states_IQ_36taxa.csv`: host states used for the reconstruction
- `results/`: the concatenated alignment (`*.fa.gz`) and per-marker alignments (`*.marker_alignments.tar.gz`), the partition file, marker occupancy tables, and the trees and concordance outputs

Proteome data were obtained from JGI's MycoCosm.

## Software

Phyling 2.5.0 (with pyhmmer 0.12.3 and ClipKIT 2.17.0), PhyKIT 2.12.0, IQ-TREE 3.0.0, ASTER/wASTRAL v1.25.4.8, R 4.6.0 with phytools 2.5.2 and ape 5.8.1
