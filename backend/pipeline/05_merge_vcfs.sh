#!/usr/bin/env bash
# Join several VCFs into one.
#   same samples in every file (e.g. one file per chromosome) -> bcftools concat
#   different samples                                         -> bcftools merge
# One input file is just copied.
# Usage: 05_merge_vcfs.sh OUT_VCF_GZ VCF [VCF ...]
source "$(dirname "$0")/lib.sh"

out=$1; shift
tmpd=$(mktemp -d)
inputs=()
i=0
for f in "$@"; do
  i=$((i+1))
  # bgzip + index every input so concat/merge can use it
  bcftools view "$f" -Oz -o "$tmpd/in$i.vcf.gz"
  index_vcf "$tmpd/in$i.vcf.gz"
  inputs+=("$tmpd/in$i.vcf.gz")
done

if (( ${#inputs[@]} == 1 )); then
  mv "${inputs[0]}" "$out"
else
  first=$(bcftools query -l "${inputs[0]}" | tr '\n' ' ')
  same=yes
  for f in "${inputs[@]}"; do
    [[ "$(bcftools query -l "$f" | tr '\n' ' ')" == "$first" ]] || same=no
  done
  if [[ $same == yes ]]; then
    log "concatenating ${#inputs[@]} files (same samples)"
    { bcftools concat -a "${inputs[@]}" -Ou | bcftools sort -T "$tmpd" -Oz -o "$out"; } 2> "$tmpd/concat.log" \
      || { tail -20 "$tmpd/concat.log" >&2; die "bcftools could not join the files"; }
  else
    log "merging ${#inputs[@]} files (different samples)"
    bcftools merge "${inputs[@]}" -Oz -o "$out"
  fi
fi
index_vcf "$out"
rm -rf "$tmpd"
log "wrote $(basename "$out") ($(bcftools query -l "$out" | wc -l) samples)"
