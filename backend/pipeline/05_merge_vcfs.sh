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
  # a VCF whose header does not define its chromosomes, FILTERs, INFO or FORMAT tags
  # (e.g. only ##fileformat and #CHROM): bcftools cannot write such records as BCF, so
  # the missing ##contig/##FILTER/##INFO/##FORMAT lines are added (bcftools reheader).
  # GT, DP, GQ, AD, PL and INFO/END get their VCF-spec types; other tags String.
  hdr=$(bcftools view -h "$f")
  if [[ $hdr != *$'\n##contig=<'* || $hdr != *$'\n##FORMAT=<'* ]]; then
    zcat -f "$f" | grep -v '^#' | cut -f1,7,8,9 > "$tmpd/cols.txt"
    {
      grep '^##' <<< "$hdr"
      cut -f1 "$tmpd/cols.txt" | uniq | sort -u | while read -r k; do
        grep -q "^##contig=<ID=$k[,>]" <<< "$hdr" || echo "##contig=<ID=$k>"; done
      cut -f2 "$tmpd/cols.txt" | tr ';' '\n' | sort -u | { grep -vx -e PASS -e . || true; } | while read -r k; do
        grep -q "^##FILTER=<ID=$k," <<< "$hdr" || echo "##FILTER=<ID=$k,Description=\"not defined in the input\">"; done
      cut -f3 "$tmpd/cols.txt" | tr ';' '\n' | { grep -vx . || true; } | sort -u | while read -r k; do
        id=${k%%=*}; grep -q "^##INFO=<ID=$id," <<< "$hdr" && continue
        if [[ $id == END ]]; then echo '##INFO=<ID=END,Number=1,Type=Integer,Description="End position">'
        elif [[ $k == *=* ]]; then echo "##INFO=<ID=$id,Number=.,Type=String,Description=\"not defined in the input\">"
        else echo "##INFO=<ID=$id,Number=0,Type=Flag,Description=\"not defined in the input\">"; fi
      done | sort -u
      cut -f4 "$tmpd/cols.txt" | tr ':' '\n' | sort -u | { grep -vx . || true; } | while read -r k; do
        grep -q "^##FORMAT=<ID=$k," <<< "$hdr" && continue
        case $k in
          GT) echo '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">' ;;
          DP) echo '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">' ;;
          GQ) echo '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">' ;;
          AD) echo '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">' ;;
          PL) echo '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Phred-scaled genotype likelihoods">' ;;
          *) echo "##FORMAT=<ID=$k,Number=.,Type=String,Description=\"not defined in the input\">" ;;
        esac
      done
      grep '^#CHROM' <<< "$hdr"
    } > "$tmpd/header$i.txt"
    added=$(( $(wc -l < "$tmpd/header$i.txt") - $(wc -l <<< "$hdr") ))
    if (( added > 0 )); then
      log "input file $i: $added header line(s) missing (chromosomes/FILTER/INFO/FORMAT), added"
      bcftools reheader -h "$tmpd/header$i.txt" -o "$tmpd/rh$i.vcf" "$f"
      f="$tmpd/rh$i.vcf"
    fi
    rm -f "$tmpd/cols.txt"
  fi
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
