#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'EOF'
Usage:
  motifs_from_bed.sh -g /path/to/genome.fa -t target.bed -b background.bed -o /out/dir -h hg38 [options]

Required:
  -g  Genome FASTA (e.g. /path/to/genome.fa)
  -t  Target BED
  -b  Background BED
  -o  HOMER Output directory
  -h  HOMER genome key (e.g. hg38, mm10), not a FASTA path

Options:
  -n  Run name/prefix (default: auto from BED filenames)
  -F  Also extract FASTA for target/background (bedtools getfasta)
  -S  Skip sort+uniq of BEDs (assumes they're already clean)
  -m  Pass -mask to HOMER (repeat-masked; default: on)
  -u  Custom HOMER -size (default: given). Example: -u 250
  -r  Run both directions (target vs bg AND bg vs target)
  -A  Provide ALL_promoters.bed to also sort/FASTA it (optional; not used by HOMER unless you decide)
  -q  Quiet (less chatter)

Examples:
  motifs_from_bed.sh -g GRCh38.fa -t UCLL.bed -b MCLL.bed -o out -h hg38 -r
  motifs_from_bed.sh -g GRCh38.fa -t T.bed -b B.bed -o out -h hg38 -F -u 200
EOF
}

# Defaults
DO_FASTA=0
SORT_UNIQ=1
MASK=1
SIZE_ARG="given"
BIDIR=0
QUIET=0
ALL_BED=""

while getopts ":g:t:b:o:h:n:FSmu:rA:q" opt; do
  case $opt in
    g) GENOME="$OPTARG" ;;
    t) TARGET="$OPTARG" ;;
    b) BG="$OPTARG" ;;
    o) OUTDIR="$OPTARG" ;;
    h) HOMER_KEY="$OPTARG" ;;
    n) RUNNAME="$OPTARG" ;;
    F) DO_FASTA=1 ;;
    S) SORT_UNIQ=0 ;;
    m) MASK=1 ;;          # default already 1; here just explicit
    u) SIZE_ARG="$OPTARG" ;;
    r) BIDIR=1 ;;
    A) ALL_BED="$OPTARG" ;;
    q) QUIET=1 ;;
    *) usage; exit 1 ;;
  esac
done

# Required checks
: "${GENOME:?Missing -g genome FASTA}"
: "${TARGET:?Missing -t target BED}"
: "${BG:?Missing -b background BED}"
: "${OUTDIR:?Missing -o output dir}"
: "${HOMER_KEY:?Missing -h HOMER genome key (e.g. hg38)}"

# Tools checks
command -v bedtools >/dev/null 2>&1 || { echo "[ERROR] bedtools not found in PATH"; exit 1; }
command -v findMotifsGenome.pl >/dev/null 2>&1 || { echo "[ERROR] HOMER findMotifsGenome.pl not in PATH"; exit 1; }

# Files checks
[ -f "$GENOME" ] || { echo "[ERROR] Genome FASTA not found: $GENOME"; exit 1; }
[ -f "${GENOME}.fai" ] || { echo "[ERROR] Missing FASTA index: ${GENOME}.fai (run: samtools faidx $GENOME)"; exit 1; }
[ -f "$TARGET" ] || { echo "[ERROR] Target BED not found: $TARGET"; exit 1; }
[ -f "$BG" ] || { echo "[ERROR] Background BED not found: $BG"; exit 1; }
[ -z "$ALL_BED" ] || [ -f "$ALL_BED" ] || { echo "[ERROR] ALL BED not found: $ALL_BED"; exit 1; }

mkdir -p "$OUTDIR"

# Derive run name if not provided
if [ -z "${RUNNAME:-}" ]; then
  tb=$(basename "${TARGET}" .bed | sed 's/_promoters$//')
  bb=$(basename "${BG}" .bed | sed 's/_promoters$//')
  RUNNAME="${tb}_vs_${bb}_${HOMER_KEY}"

fi


log() { [ "$QUIET" -eq 1 ] || echo "$@"; }

# Optionally sort+uniq BEDs in-place (creates a temp then mv)
maybe_sort_uniq() {
  local bed="$1"
  if [ "$SORT_UNIQ" -eq 1 ]; then
    log "[INFO] Sorting & deduplicating: $(basename "$bed")"
    local tmp
    tmp=$(mktemp)
    bedtools sort -i "$bed" | uniq > "$tmp"
    mv "$tmp" "$bed"
  fi
}

maybe_sort_uniq "$TARGET"
maybe_sort_uniq "$BG"
[ -z "$ALL_BED" ] || maybe_sort_uniq "$ALL_BED"

# Optionally extract FASTA
maybe_getfasta() {
  local bed="$1"
  local fa="$2"
  if [ "$DO_FASTA" -eq 1 ]; then
    log "[INFO] Extracting FASTA: $(basename "$bed") -> $(basename "$fa")"
    bedtools getfasta -fi "$GENOME" -bed "$bed" -s -name -fo "$fa"
    [ "$QUIET" -eq 1 ] || echo "[INFO] Sequences: $(grep -c '^>' "$fa")"
  fi
}

maybe_getfasta "$TARGET" "$OUTDIR/${RUNNAME}.target.fa"
maybe_getfasta "$BG"     "$OUTDIR/${RUNNAME}.background.fa"
[ -z "$ALL_BED" ] || maybe_getfasta "$ALL_BED" "$OUTDIR/ALL_promoters.fa"

# Build HOMER args
MASK_FLAG=$([ "$MASK" -eq 1 ] && echo "-mask" || echo "")
SIZE_FLAG="-size $SIZE_ARG"

run_homer_once() {
  local tbed="$1"
  local bbed="$2"
  local name="$3"
  local dst="$OUTDIR/homer_out/${name}_${HOMER_KEY}"
  mkdir -p "$dst"
  log "[INFO] HOMER: $(basename "$tbed") vs $(basename "$bbed") -> $dst"
  findMotifsGenome.pl "$tbed" "$HOMER_KEY" "$dst" $SIZE_FLAG $MASK_FLAG -bg "$bbed"
  log "[DONE] HOMER finished: $dst"
}

# Forward direction
run_homer_once "$TARGET" "$BG" "$RUNNAME"

# Optional reverse direction
if [ "$BIDIR" -eq 1 ]; then
  # reverse name
  tb=$(basename "${TARGET%.*}")
  bb=$(basename "${BG%.*}")
  run_homer_once "$BG" "$TARGET" "${bb}_vs_${tb}"
fi

# List outputs
[ "$QUIET" -eq 1 ] || { echo; echo "[SUMMARY] Outputs under: $OUTDIR"; ls -lh "$OUTDIR" || true; ls -lh "$OUTDIR/homer_out" || true; }
