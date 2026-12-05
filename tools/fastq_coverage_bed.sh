#!/usr/bin/env bash
# Covered regions of a person's reads, as a BED file (outside the pipeline; Round 76).
# Made for an exome VCF whose capture BED is unknown: the regions the person's own
# reads cover with depth >= MIN_DEPTH are used as its CAPTURE_BED (test, user decision).
#
# Input: the whole-genome gVCF the pipeline made from the person's FASTQ (or BAM/CRAM):
#   data/work/CASE/inputs/LABEL/gvcf_KEY/person.g.vcf.gz
# Its records (0/0 blocks and variants) carry FORMAT/DP (a block's lowest depth), so
# bcftools writes the records with DP >= MIN_DEPTH as BED lines (POS0, END).
#
# Usage (in the image):
#   docker run --rm -v $HOME/prs_test/data:/app/data -v $HOME/prs_test/tools:/app/tools prs_estimate \
#     bash /app/tools/fastq_coverage_bed.sh GVCF OUT_BED [MIN_DEPTH]
#   MIN_DEPTH  default 10 (the pipeline's MIN_DP)
# Writes OUT_BED (chromosome names as the gVCF) and OUT_BED with .nochr.bed (no "chr").
set -euo pipefail
gvcf=$1; out=$2; min=${3:-10}
bcftools query -i "FMT/DP>=$min" -f '%CHROM\t%POS0\t%END\n' "$gvcf" > "$out"
sed 's/^chr//' "$out" > "${out%.bed}.nochr.bed"
echo "$(wc -l < "$out") regions with depth >= $min: $out" >&2
