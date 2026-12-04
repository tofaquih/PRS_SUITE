#!/usr/bin/env bash
# GRCh38 VCF -> GRCh37 VCF with CrossMap.
# NOT USED by run_pipeline.sh since Round 37: each build now runs natively and
# only weight positions are lifted (lift_weight_positions.py). Kept until the
# user decides whether to delete it.
# Variants that cannot be mapped are written to OUT.unmap and counted.
# Usage: 06_liftover_grch38_to_grch37.sh OUT_VCF_GZ IN_VCF_GZ
source "$(dirname "$0")/lib.sh"

out=$1; in=$2
need_file "$CHAIN_GRCh38_to_GRCh37" "GRCh38->GRCh37 chain file"
need_file "$FASTA_GRCh37" "GRCh37 FASTA"
# chain must use the same chromosome names as the GRCh37 FASTA (1..22).
# The Ensembl chain does; the UCSC hg38ToHg19 chain uses chr1.. and would map nothing.
chain_chr=$( (zcat -f "$CHAIN_GRCh38_to_GRCh37" | grep -m1 '^chain' | awk '{print $8}') || true)
[[ $chain_chr != chr* ]] || die "chain file uses 'chr' names ($chain_chr); use the Ensembl GRCh38_to_GRCh37.chain.gz"
tmpd=$(mktemp -d)

# chain and target FASTA use 1..22 names: drop any "chr" prefix first
for c in $CHROMS X Y M MT; do echo -e "chr$c\t$c"; done > "$tmpd/rename.txt"
bcftools annotate --rename-chrs "$tmpd/rename.txt" "$in" -Ov -o "$tmpd/in.vcf"

log "lifting over GRCh38 -> GRCh37"
CrossMap vcf "$CHAIN_GRCh38_to_GRCh37" "$tmpd/in.vcf" "$FASTA_GRCh37" "$tmpd/lifted.vcf" >&2
bcftools sort "$tmpd/lifted.vcf" -Oz -o "$out"
index_vcf "$out"
n_in=$(bcftools view -H "$in" | wc -l)
n_out=$(bcftools view -H "$out" | wc -l)
n_unmap=$(grep -vc '^#' "$tmpd/lifted.vcf.unmap" || true)
cp "$tmpd/lifted.vcf.unmap" "${out%.vcf.gz}.unmap.vcf" 2>/dev/null || true
echo -e "variants_in\t$n_in\nvariants_lifted\t$n_out\nvariants_unmapped\t$n_unmap" > "${out%.vcf.gz}.liftover_counts.tsv"
rm -rf "$tmpd"
log "lifted $n_out of $n_in variants ($n_unmap unmapped)"
