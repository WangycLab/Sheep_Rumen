set -euo pipefail

echo "[INFO] Start time: $(date)"
echo "[INFO] Host: $(hostname)"
echo "[INFO] CPUs: ${SLURM_CPUS_PER_TASK}"
echo "[INFO] Memory: ${SLURM_MEM_PER_NODE:-NA}"

############################################################
# 0. Path configuration (edit before running)
############################################################

# Kraken2 build executable
KRAKEN2_BUILD="/path/to/kraken2-build"

# Official Kraken2 sheep rumen database (read-only)
OFFICIAL_DB_ROOT="/path/to/official/kraken2_sheep_rumen_db"
OFFICIAL_DB="${OFFICIAL_DB_ROOT}/kraken2_db_sheep-rumen_v1"

# Original FASTA and taxonomy files
ORIG_FASTA="${OFFICIAL_DB}/taxonomy/library/library.fna"
ORIG_MAP="${OFFICIAL_DB}/seqid2taxid.map"
ORIG_TAXONOMY="${OFFICIAL_DB}/taxonomy"

# Working directory for building the filtered database
WORKDIR="/path/to/workdir/kraken2_filtered_db"

# Genome whitelist (one genome ID per line)
KEEP_GENOMES="keep.genomes.txt"

############################################################
# 1. Sanity checks
############################################################

if [ ! -x "$KRAKEN2_BUILD" ]; then
  echo "[ERROR] kraken2-build not found: $KRAKEN2_BUILD"
  exit 1
fi

for f in "$ORIG_FASTA" "$ORIG_MAP" "$KEEP_GENOMES"; do
  if [ ! -f "$f" ]; then
    echo "[ERROR] Missing required file: $f"
    exit 1
  fi
done

mkdir -p "$WORKDIR"
cd "$WORKDIR"

############################################################
# 2. Generate filtered FASTA
############################################################

echo "[INFO] Generating filtered_genomes.fna"

awk '
NR==FNR {
  keep[$1]=1
  next
}
/^>/ {
  hdr=substr($0,2)
  split(hdr,a,"_")
  if (keep[a[1]]) {
    print
    keep_flag=1
  } else {
    keep_flag=0
  }
  next
}
{
  if (keep_flag) print
}
' "$KEEP_GENOMES" "$ORIG_FASTA" > filtered_genomes.fna

############################################################
# 3. Generate filtered seqid2taxid map
############################################################

echo "[INFO] Generating seqid2taxid.filtered.map"

awk '
NR==FNR {
  keep[$1]=1
  next
}
{
  split($1,a,"_")
  if (keep[a[1]]) print
}
' "$KEEP_GENOMES" "$ORIG_MAP" > seqid2taxid.filtered.map

############################################################
# 4. Consistency check between FASTA and taxid map
############################################################

echo "[INFO] Checking FASTA / taxid map consistency"

grep '^>' filtered_genomes.fna | sed 's/^>//' | sort > _fasta.ids
cut -f1 seqid2taxid.filtered.map | sort > _map.ids

if ! diff -q _fasta.ids _map.ids > /dev/null; then
  echo "[ERROR] FASTA headers and seqid2taxid.map do not match"
  exit 1
fi

rm -f _fasta.ids _map.ids

############################################################
# 5. Initialize new Kraken2 database
############################################################

DB_DIR="${WORKDIR}/kraken2_db"

rm -rf "$DB_DIR"
mkdir -p "$DB_DIR"

cp -r "$ORIG_TAXONOMY" "$DB_DIR/"
cp seqid2taxid.filtered.map "$DB_DIR/seqid2taxid.map"

############################################################
# 6. Add FASTA to Kraken2 library
############################################################

echo "[INFO] Adding FASTA to Kraken2 library"

"$KRAKEN2_BUILD" \
  --add-to-library filtered_genomes.fna \
  --db "$DB_DIR"

############################################################
# 7. Build Kraken2 database
############################################################

echo "[INFO] Building Kraken2 database"

"$KRAKEN2_BUILD" \
  --build \
  --threads "${SLURM_CPUS_PER_TASK}" \
  --db "$DB_DIR"

echo "[INFO] Finished at $(date)"
