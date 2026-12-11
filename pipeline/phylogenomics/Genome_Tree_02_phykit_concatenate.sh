#!/bin/bash
#SBATCH --job-name=GT02_concat
#SBATCH --account=fc_lofgrenlab1
#SBATCH --partition=savio4_htc
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=4:00:00
#SBATCH --output=logs/Genome_Tree_02_concatenate.%j.log
# Submit from the project folder after Genome_Tree_01 finishes
##SBATCH --mail-user=YOUR_EMAIL@berkeley.edu   # to get emails: put your address here and delete one "#"

# Keeps the Phyling marker alignments found in >= MIN_OCCUPANCY of the taxa, concatenates them with
# PhyKIT create_concat (supermatrix, partition file, occupancy table and plot), converts the partition
# file to IQ-TREE format, writes a per-taxon occupancy summary, and copies the outputs to RESULTS_DIR:
# supermatrix gzipped, per-marker alignments as one .tar.gz (because they biiiiig)
# The uncompressed supermatrix lives in WORK_DIR/concat for steps 03 and 05.

set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
[ -f config.txt ] || { echo "ERROR: submit from the project folder (needs config.txt)"; exit 1; }
source config.txt
unset PYTHONPATH PYTHONHOME                      # keep other Pythons/conda out of the way
export PATH="$PHYLING_ENV/bin:$PATH"
echo "phykit: $(phykit --version 2>&1 | grep -m1 'Version' || true)"

ALN="$WORK_DIR/$ALIGN_OUTDIR"
[ -d "$ALN" ] || { echo "ERROR: $ALN not found - did Genome_Tree_01 finish?"; exit 1; }

# --- Taxa check: alignments must contain exactly the taxa in SPECIES_LIST ---
tr -d '\r' < "$SPECIES_LIST" | awk 'NF{print $1}' | sort -u > "$WORK_DIR/taxa_in_list.txt"
awk '/^>/{sub(/^>/,""); print $1}' "$ALN"/*.aa.mfa | sort -u > "$WORK_DIR/taxa_in_alignments.txt"
if ! diff -q "$WORK_DIR/taxa_in_list.txt" "$WORK_DIR/taxa_in_alignments.txt" > /dev/null; then
  echo "ERROR: taxa in alignments do not match $SPECIES_LIST (< list only, > alignments only):"
  diff "$WORK_DIR/taxa_in_list.txt" "$WORK_DIR/taxa_in_alignments.txt" || true
  exit 1
fi
NTAXA=$(wc -l < "$WORK_DIR/taxa_in_list.txt")
echo "Taxa: $NTAXA (alignments match $SPECIES_LIST)"

# --- Occupancy filter: keep markers present in >= MIN_OCCUPANCY of taxa ---
MIN_TAXA=$(awk -v n="$NTAXA" -v f="$MIN_OCCUPANCY" 'BEGIN{m=n*f; print (m==int(m)) ? m : int(m)+1}')
OCC=$(awk -v f="$MIN_OCCUPANCY" 'BEGIN{print f*100}')
NAME="$PROJECT.${NTAXA}_taxa.$MARKERSET.occ$OCC"
OUT="$WORK_DIR/concat"
rm -rf "$OUT"; mkdir -p "$OUT"
LIST="$OUT/$NAME.markers.txt"

cd "$ALN"                                        # so partition names stay short
: > "$LIST"
for f in *.aa.mfa; do
  n=$(grep -c '^>' "$f")
  if [ "$n" -ge "$MIN_TAXA" ]; then echo "$f" >> "$LIST"; fi
done
NALL=$(ls *.aa.mfa | wc -l)
NKEEP=$(wc -l < "$LIST")
echo "Markers: $NALL from Phyling; $NKEEP kept with >= $MIN_TAXA of $NTAXA taxa (${OCC}% occupancy)"
[ "$NKEEP" -gt 0 ] || { echo "ERROR: no markers passed the occupancy filter"; exit 1; }

# --- Concatenate with PhyKIT ---
phykit create_concat -a "$LIST" -p "$OUT/$NAME" --plot-occupancy
cd "$OUT"
[ -s "$NAME.fa" ] && [ -s "$NAME.partition" ] || { echo "ERROR: PhyKIT outputs missing"; ls -l; exit 1; }
NSEQ=$(grep -c '^>' "$NAME.fa")
[ "$NSEQ" -eq "$NTAXA" ] || { echo "ERROR: supermatrix has $NSEQ sequences, expected $NTAXA"; exit 1; }

# --- Partition file for IQ-TREE ---
# PhyKIT writes "AUTO, <marker>.aa.mfa=a-b"; IQ-TREE's RAxML-style format needs a data type,
# so convert to "PROT, <marker> = a-b". Models are chosen later by ModelFinder in step 03.
sed -E 's/^AUTO, (.+)\.aa\.mfa=/PROT, \1 = /' "$NAME.partition" > "$NAME.partitions.txt"
NPART=$(grep -c . "$NAME.partitions.txt")
NPROT=$(grep -c '^PROT, ' "$NAME.partitions.txt")
[ "$NPART" -eq "$NKEEP" ] && [ "$NPROT" -eq "$NKEEP" ] || { echo "ERROR: partition conversion failed ($NPROT of $NPART lines converted, expected $NKEEP)"; exit 1; }
echo "Supermatrix: $NSEQ taxa, $NPART partitions, $(du -h "$NAME.fa" | cut -f1)"
echo "Partition file for IQ-TREE, first and last lines:"
head -n 3 "$NAME.partitions.txt"; tail -n 1 "$NAME.partitions.txt"

# --- Per-taxon occupancy summary (how many kept markers each taxon is missing) ---
awk -F'\t' -v total="$NKEEP" '
  NR==FNR {miss[$1]=0; next}
  $5!="" {n=split($5,a,";"); for(i=1;i<=n;i++) if(a[i]!="") miss[a[i]]++}
  END {for(t in miss) printf "%s\t%d\t%d\t%.1f\n", t, total-miss[t], miss[t], 100*miss[t]/total}' \
  "$WORK_DIR/taxa_in_list.txt" "$NAME.occupancy" | sort -t$'\t' -k3,3nr > per_taxon.tmp
{ printf "taxon\tmarkers_present\tmarkers_missing\tpercent_missing\n"; cat per_taxon.tmp; } > "$NAME.occupancy_per_taxon.tsv"
rm -f per_taxon.tmp
echo "Per-taxon occupancy (of $NKEEP markers), most missing first:"
column -t "$NAME.occupancy_per_taxon.tsv"

# --- Copy results (clear this step's earlier outputs first) ---
mkdir -p "$RESULTS_DIR"
rm -f "$RESULTS_DIR/$NAME".*
gzip -c "$NAME.fa" > "$RESULTS_DIR/$NAME.fa.gz"
cp "$NAME.partitions.txt" "$LIST" "$RESULTS_DIR/"
for f in "$NAME".occupancy*; do [ -e "$f" ] && cp "$f" "$RESULTS_DIR/"; done
tar -czf "$RESULTS_DIR/$NAME.marker_alignments.tar.gz" -C "$ALN" -T "$LIST"

echo "=== Done. In $RESULTS_DIR: ==="
for f in "$RESULTS_DIR/$NAME"*; do echo "$(du -h "$f" | cut -f1)  $(basename "$f")"; done