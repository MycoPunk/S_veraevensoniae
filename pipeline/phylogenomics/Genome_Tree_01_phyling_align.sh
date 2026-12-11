#!/bin/bash
#SBATCH --job-name=GT01_align
#SBATCH --account=fc_lofgrenlab1
#SBATCH --partition=savio4_htc
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=12:00:00
#SBATCH --output=logs/Genome_Tree_01_align.%j.log
# Submit from the project folder:  sbatch pipeline/phylogenomics/Genome_Tree_01_phyling_align.sh
##SBATCH --mail-user=YOUR_EMAIL@berkeley.edu   # to get emails: put your address here and delete one "#"

# Copies the proteomes in SPECIES_LIST to scratch (one sequence per line), then runs Phyling v2 "align":
# HMM search against MARKERSET (BUSCO score cutoffs), keeps the top hit per taxon per marker,
# aligns each marker with hmmalign and trims it with ClipKIT. Output: one alignment per marker.

set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
[ -f config.txt ] || { echo "ERROR: submit from the project folder (needs config.txt)"; exit 1; }
source config.txt
unset PYTHONPATH PYTHONHOME                      # keep other Pythons/conda out of the way
export PATH="$PHYLING_ENV/bin:$PATH"

echo "=== Software versions ==="
echo "phyling: $(phyling --version)"
python -c 'import pyhmmer, clipkit, Bio; print("pyhmmer:", pyhmmer.__version__); print("clipkit:", clipkit.__version__ if hasattr(clipkit,"__version__") else "see phyling_env.yml"); print("biopython:", Bio.__version__)'

MARKER_PATH="$HMM_DIR/$MARKERSET"
[ -d "$MARKER_PATH/hmms" ] || { echo "ERROR: marker set not found: $MARKER_PATH"; exit 1; }
echo "Marker set: $MARKER_PATH ($(ls "$MARKER_PATH/hmms" | wc -l) HMMs)"
[ -f "$MARKER_PATH/scores_cutoff" ] && echo "BUSCO scores_cutoff present"

# --- Copy proteomes for the taxa in SPECIES_LIST, one sequence per line ---
# Phyling indexes the FASTA files (pyfaidx), which needs consistent line wrapping; the JGI
# proteomes have blank lines and uneven wrapping. Clean copies go to scratch; lab genome files are never changed.
PEP_DIR="$WORK_DIR/pep"
rm -rf "$PEP_DIR"; mkdir -p "$PEP_DIR"
MISSING=0
while IFS= read -r g || [ -n "$g" ]; do
  g=$(echo "$g" | tr -d '\r' | xargs)
  [ -z "$g" ] && continue
  src="$GENOMES_DIR/$g/$GENOME_PEP_SUBDIR/$g.$GENOME_PEP_EXT"
  if [ -s "$src" ]; then
    awk '{gsub(/\r/,"")} /^>/{if(s!="")print s; print; s=""; next} {gsub(/[ \t]/,""); s=s $0} END{if(s!="")print s}' \
      "$src" > "$PEP_DIR/$g.fasta"
    n_in=$(grep -c '^>' "$src"); n_out=$(grep -c '^>' "$PEP_DIR/$g.fasta")
    [ "$n_in" -eq "$n_out" ] || { echo "ERROR: $g sequence count changed ($n_in -> $n_out)"; exit 1; }
  else
    echo "MISSING: $src"; MISSING=$((MISSING+1))
  fi
done < "$SPECIES_LIST"
NLIST=$(grep -c . "$SPECIES_LIST")
NPEP=$(ls "$PEP_DIR" | wc -l)
echo "Taxa in $SPECIES_LIST: $NLIST   copied: $NPEP"
[ "$MISSING" -eq 0 ] && [ "$NPEP" -eq "$NLIST" ] || { echo "ERROR: some proteomes missing"; exit 1; }

# --- Phyling align ---
cd "$WORK_DIR"
phyling align -I "$PEP_DIR" -m "$MARKER_PATH/hmms" -o "$ALIGN_OUTDIR" \
  --seqtype pep -M hmmalign -t "$SLURM_CPUS_PER_TASK" -v

echo "=== Done ==="
echo "Marker alignments in $WORK_DIR/$ALIGN_OUTDIR: $(find "$ALIGN_OUTDIR" -type f | wc -l) files"
ls "$ALIGN_OUTDIR" | head -n 5 || true