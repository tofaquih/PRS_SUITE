#!/usr/bin/env bash
# Remove imputed variants (INFO/IMP) with DR2 below a threshold.
# Directly genotyped variants are kept whatever their DR2.
# Usage: 10_filter_dr2.sh OUT_VCF_GZ IN_VCF_GZ THRESHOLD
source "$(dirname "$0")/lib.sh"

out=$1; in=$2; t=$3
if [[ $(bcftools query -l "$in" | wc -l) -eq 1 ]]; then
  log "WARNING: single sample. DR2 here reflects this person's own genotypes, not imputation"
  log "WARNING: quality: confident homozygotes get DR2=0 and are removed. See README."
fi
bcftools view -e "INFO/IMP=1 && INFO/DR2<$t" "$in" -Oz -o "$out"
index_vcf "$out"
log "DR2 >= $t: kept $(bcftools view -H "$out" | wc -l) of $(bcftools view -H "$in" | wc -l) variants"
