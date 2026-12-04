#!/usr/bin/env bash
# Phase and impute with Beagle against the panel of the data's own build
# (GRCh37: 1000 Genomes Phase 3; GRCh38: HGDP+1kGP), one chromosome at a
# time, then join the chromosomes.
#
# Beagle drops target variants that are not in the panel. Score variants
# that were genotyped but are absent from the panel are added back afterwards
# (genotype only, no DS), so imputation never loses a measured score variant.
#
# Usage: 09_impute_beagle.sh OUT_VCF_GZ IN_VCF_GZ SCORE_SITES_TXT BUILD
source "$(dirname "$0")/lib.sh"

out=$1; in=$2; sites=$3; build=$4
panel_pattern=$(build_var PANEL_PATTERN "$build")
map_pattern=$(build_var MAP_PATTERN "$build")
fasta=$(build_var FASTA "$build")
[[ -n $panel_pattern ]] || die "no imputation panel configured for build '$build'"
pre=$(chr_prefix "$fasta")   # data chromosome names follow the FASTA: 1 or chr1
need_file "$BEAGLE_JAR" "Beagle jar"
tmpd=$(mktemp -d)
parts=()
missing_maps=()

present=$(bcftools index -s "$in" | cut -f1)
for c in $CHROMS; do
  grep -qx "$pre$c" <<< "$present" || continue
  panel=$(chr_path "$panel_pattern" "$c")
  map=$(chr_path "$map_pattern" "$c")
  need_file "$panel" "$build Beagle reference panel for chromosome $c"
  map_arg=()
  if [[ -s "$map" ]]; then map_arg=("map=$map"); else missing_maps+=("$c"); fi
  log "Beagle ($build): chromosome $pre$c"
  java $BEAGLE_JAVA_OPTS -jar "$BEAGLE_JAR" gt="$in" ref="$panel" "${map_arg[@]}" \
       chrom="$pre$c" out="$tmpd/chr$c" nthreads="$THREADS" > "$tmpd/chr$c.stdout"
  index_vcf "$tmpd/chr$c.vcf.gz"
  parts+=("$tmpd/chr$c.vcf.gz")
done
(( ${#parts[@]} )) || die "no chromosomes 1-22 in $in"
if (( ${#missing_maps[@]} )); then
  log "WARNING: no genetic map for chromosome(s) ${missing_maps[*]}; Beagle used its default (1 cM per Mb)"
fi

bcftools concat "${parts[@]}" -Oz -o "$tmpd/imputed.vcf.gz"
index_vcf "$tmpd/imputed.vcf.gz"

# genotyped score variants that Beagle dropped (not in the panel)
bcftools view -T "$sites" "$in" -Oz -o "$tmpd/score_genotyped.vcf.gz"
index_vcf "$tmpd/score_genotyped.vcf.gz"
bcftools isec -C -c none -w1 "$tmpd/score_genotyped.vcf.gz" "$tmpd/imputed.vcf.gz" -Oz -o "$tmpd/not_in_panel.vcf.gz"
index_vcf "$tmpd/not_in_panel.vcf.gz"
n_back=$(bcftools view -H "$tmpd/not_in_panel.vcf.gz" | wc -l)

if (( n_back > 0 )); then
  bcftools concat -a "$tmpd/imputed.vcf.gz" "$tmpd/not_in_panel.vcf.gz" -Ou \
    | bcftools sort -T "$tmpd" -Oz -o "$out"
else
  cp "$tmpd/imputed.vcf.gz" "$out"
fi
index_vcf "$out"
cat "$tmpd"/chr*.log > "${out%.vcf.gz}.beagle.log"
echo -e "score_variants_added_back_not_in_panel\t$n_back\nchromosomes_without_map\t${missing_maps[*]:-none}" \
  > "${out%.vcf.gz}.impute_counts.tsv"
rm -rf "$tmpd"
log "wrote $out ($n_back genotyped score variants not in the panel added back)"
