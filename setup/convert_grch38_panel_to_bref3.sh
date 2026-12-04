#!/usr/bin/env bash
# Convert the GRCh38 HGDP+1kGP phased BCFs (chr1-22) to bref3 for Beagle.
# Run on the host (WSL), from anywhere:
#   bash ~/prs_estimate/setup/convert_grch38_panel_to_bref3.sh
#
# Reads:  reference/reference_population/hgdp_1kgp/GRCh38/hgdp1kgp_chr{N}.filtered.SNV_INDEL.phased.shapeit5.bcf
# Writes: reference/imputation/panels/GRCh38/hgdp1kgp_chr{N}.bref3
# Chromosomes that already have a bref3 file are skipped, so the script can be
# re-run after an interruption. Each file is written to .tmp first and renamed
# only when its conversion finished, so a half-written file is never left behind.
set -euo pipefail

PROJECT=~/prs_estimate
REF=$PROJECT/reference
IN_DIR=reference_population/hgdp_1kgp/GRCh38
OUT_DIR=reference/imputation/panels/GRCh38
BREF3_JAR=bref3.27Feb25.75f.jar

mkdir -p "$PROJECT/$OUT_DIR"

for c in $(seq 1 22); do
  out="$PROJECT/$OUT_DIR/hgdp1kgp_chr$c.bref3"
  in="$REF/$IN_DIR/hgdp1kgp_chr$c.filtered.SNV_INDEL.phased.shapeit5.bcf"
  if [[ -s "$out" ]]; then
    echo "chr$c: already converted, skipping"
    continue
  fi
  [[ -s "$in" ]] || { echo "chr$c: input not found: $in" >&2; exit 1; }
  echo "chr$c: converting ($(date '+%H:%M:%S'))"
  docker run --rm -v "$REF:/r" -v "$PROJECT/vendor:/v" prs_estimate bash -c "
    set -o pipefail
    bcftools view -Ov /r/$IN_DIR/hgdp1kgp_chr$c.filtered.SNV_INDEL.phased.shapeit5.bcf 2>/dev/null \
    | java -jar /v/$BREF3_JAR > /r/imputation/panels/GRCh38/hgdp1kgp_chr$c.bref3.tmp"
  mv "$out.tmp" "$out"
  echo "chr$c: done ($(date '+%H:%M:%S'))"
done

ls -lh "$PROJECT/$OUT_DIR"
