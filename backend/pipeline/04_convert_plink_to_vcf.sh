#!/usr/bin/env bash
# PLINK .bed/.bim/.fam -> bgzipped VCF.
# REF/ALT here are PLINK's guess; step 07 fixes them against the reference.
# Usage: 04_convert_plink_to_vcf.sh OUT_VCF_GZ PLINK_PREFIX
source "$(dirname "$0")/lib.sh"

out=$1; prefix=$2
log "converting the PLINK set to VCF (plink2)"
plink2 --bfile "$prefix" --export vcf bgz id-paste=iid --out "${out%.vcf.gz}" >/dev/null
index_vcf "$out"
log "wrote $(basename "$out")"
