#!/usr/bin/env bash
# Convert the GRCh38 HGDP + 1kGP phased BCFs to bref3 for Beagle imputation.
#
#   reads:  reference/reference_population/hgdp_1kgp/GRCh38/hgdp1kgp_chr{N}.filtered.SNV_INDEL.phased.shapeit5.bcf
#   writes: reference/imputation/panels/GRCh38/hgdp1kgp_chr{N}.bref3
#
# Uses the prs_estimate Docker image (bcftools) and vendor/bref3.27Feb25.75f.jar.
# Chromosomes that already have a bref3 file are skipped, so the script can be
# re-run after an interruption. Each file is written under a temporary name and
# only renamed when its conversion finished, so a stopped run never leaves a
# half-written bref3 behind.
#
# Usage (from anywhere):  bash ~/prs_estimate/setup/convert_hgdp_grch38_to_bref3.sh
set -euo pipefail

PROJECT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
REF="$PROJECT/reference"
SRC="reference_population/hgdp_1kgp/GRCh38"
OUT="imputation/panels/GRCh38"
JAR="bref3.27Feb25.75f.jar"

[[ -d "$REF/$SRC" ]] || { echo "missing folder: $REF/$SRC"; exit 1; }
[[ -f "$PROJECT/vendor/$JAR" ]] || { echo "missing: $PROJECT/vendor/$JAR"; exit 1; }
mkdir -p "$REF/$OUT"

for c in $(seq 1 22); do
  bcf="$SRC/hgdp1kgp_chr$c.filtered.SNV_INDEL.phased.shapeit5.bcf"
  out="$OUT/hgdp1kgp_chr$c.bref3"

  if [[ -s "$REF/$out" ]]; then
    echo "chr$c: already converted, skipping"
    continue
  fi
  [[ -f "$REF/$bcf" ]] || { echo "chr$c: missing $REF/$bcf"; exit 1; }

  echo "chr$c: converting ($(date '+%H:%M:%S'))"
  docker run --rm -v "$REF:/r" -v "$PROJECT/vendor:/v" prs_estimate bash -c "
    set -o pipefail
    bcftools view -Ov /r/$bcf 2>/dev/null | java -jar /v/$JAR > /r/$out.tmp && mv /r/$out.tmp /r/$out"
  echo "chr$c: done ($(date '+%H:%M:%S'))"
done

ls -lh "$REF/$OUT"
