#!/usr/bin/env bash
# Make a VCF consistent with the genome FASTA of its own build (and so with
# that build's Beagle panel): chromosome names as in the FASTA (1..22 or
# chr1..chr22), only chromosomes in CHROMS, multiallelic sites split, REF/ALT
# matched to the FASTA, sites that cannot be matched removed.
#
# MODE=array (VCF and PLINK input; strand is not known):
#   bcftools +fixref -m flip swaps REF/ALT and flips strand for non-ambiguous
#   SNPs. Indels are passed through unchanged (+fixref only handles SNPs).
#   A/T and C/G SNPs cannot be resolved this way: with DROP_AMBIGUOUS=yes they
#   are removed; with "no" (default, Round 57) +fixref -m flip-all is used instead,
#   which keeps them on the strand they are written on and swaps REF/ALT (and the
#   genotypes) where the ALT is the FASTA base.
#   (Round 42 fix: +fixref -d was used before; it also removed EVERY indel.)
# MODE=sequencing (FASTQ/BAM input; genotypes were called against the FASTA,
#   so strand is already correct): +fixref is not run, nothing ambiguous is dropped.
# In both modes bcftools norm -c x then removes any site (SNP or indel) whose
# REF disagrees with the FASTA. Indels are NOT moved (Round 72, as PGS Catalog: the
# weights, the person and the reference are matched with their alleles as written):
# norm's REF check also left-aligns, so every record it moved is put back at its own
# position and alleles (--old-rec-tag). Variant IDs are set to CHROM:POS:REF:ALT.
# Before all that (Round 71, genotype_qc in lib.sh): records whose FILTER is not PASS
# or "." are removed (VCF_REQUIRE_PASS=yes), and genotypes with FORMAT/DP < MIN_DP or
# FORMAT/GQ < MIN_GQ are set to missing (only where the file has DP / GQ).
#
# Writes OUT, OUT_PREFIX.harmonize_log.txt (+fixref / norm statistics) and
# OUT_PREFIX.harmonize_counts.tsv (variants removed at each step).
# Usage: 07_harmonize_to_reference.sh OUT_VCF_GZ IN_VCF_GZ MODE FASTA
source "$(dirname "$0")/lib.sh"

out=$1; in=$2; mode=$3; fasta=$4
need_file "$fasta.fai" "FASTA index (samtools faidx)"
[[ $mode == array || $mode == sequencing ]] || die "MODE must be array or sequencing"
tmpd=$(mktemp -d)
count() { bcftools view -H "$1" | wc -l; }
# match the FASTA's chromosome naming
if [[ -n $(chr_prefix "$fasta") ]]; then
  for c in $CHROMS X Y M MT; do echo -e "$c\tchr$c"; done > "$tmpd/rename.txt"
  keep=$(for c in $CHROMS; do printf 'chr%s,' "$c"; done); keep=${keep%,}
else
  for c in $CHROMS X Y M MT; do echo -e "chr$c\t$c"; done > "$tmpd/rename.txt"
  keep=$(echo $CHROMS | tr ' ' ',')
fi

log "harmonizing to $(basename "$fasta") (mode: $mode)"
n_in=$(count "$in")
# 0. FILTER and genotype quality
read -r n_filter m_before m_after < <(genotype_qc "$in" "$tmpd/q.bcf")
log "genotype quality: $n_filter records removed (FILTER not PASS), $((m_after - m_before)) genotypes set to missing (DP < $MIN_DP or GQ < $MIN_GQ)"
# 1. chromosome names, kept chromosomes, multiallelic sites split
# (bcftools' own messages go to files in the temp folder and are shown only on failure, Round 63)
{ bcftools annotate --rename-chrs "$tmpd/rename.txt" "$tmpd/q.bcf" -Ou \
  | bcftools view -t "$keep" -Ou \
  | bcftools norm -m -any -Ob -o "$tmpd/a.bcf"; } 2> "$tmpd/split.log" \
  || { tail -20 "$tmpd/split.log" >&2; die "bcftools could not split the multiallelic sites"; }
n_chrom=$(count "$tmpd/a.bcf")
# 2. strand / REF-ALT order (array input only)
if [[ $mode == array ]]; then
  fmode=flip; [[ $DROP_AMBIGUOUS == no ]] && fmode=flip-all
  bcftools +fixref "$tmpd/a.bcf" -Ob -o "$tmpd/b.bcf" -- -f "$fasta" -m $fmode 2> "$tmpd/fixref.log" \
    || { tail -20 "$tmpd/fixref.log" >&2; die "bcftools +fixref failed"; }
else
  mv "$tmpd/a.bcf" "$tmpd/b.bcf"
fi
# 3. A/T and C/G SNPs (array input, DROP_AMBIGUOUS=yes)
if [[ $mode == array && $DROP_AMBIGUOUS == yes ]]; then
  bcftools view -e 'TYPE="snp" && ((REF="A" && ALT="T") || (REF="T" && ALT="A") || (REF="C" && ALT="G") || (REF="G" && ALT="C"))' \
    "$tmpd/b.bcf" -Ob -o "$tmpd/c.bcf"
else
  mv "$tmpd/b.bcf" "$tmpd/c.bcf"
fi
n_noamb=$(count "$tmpd/c.bcf")
# 4. remove sites whose REF does not match the FASTA; sort; IDs
{ bcftools norm -f "$fasta" -c x --old-rec-tag OREC "$tmpd/c.bcf" -Ov 2> "$tmpd/norm.log" \
  | awk 'BEGIN {FS = OFS = "\t"} /^#/ {print; next}
         match($8, /(^|;)OREC=[^;]+/) {s = substr($8, RSTART, RLENGTH); sub(/^;?OREC=/, "", s)
                                       split(s, o, "|"); $2 = o[2]; $4 = o[3]; $5 = o[4]} {print}' \
  | bcftools annotate -x INFO/OREC -Ou \
  | bcftools sort -Ou -T "$tmpd" 2> "$tmpd/sort.log" \
  | bcftools annotate --set-id '%CHROM:%POS:%REF:%ALT' -Oz -o "$out"; } \
  || { tail -20 "$tmpd/norm.log" "$tmpd/sort.log" >&2; die "bcftools could not check REF / sort the genotypes"; }
index_vcf "$out"
n_out=$(count "$out")
cat "$tmpd/split.log" "$tmpd"/fixref.log "$tmpd/norm.log" 2>/dev/null | grep -E "^NS|total/split" > "${out%.vcf.gz}.harmonize_log.txt" || true
{
  echo -e "variants_in\t$n_in"
  echo -e "removed_FILTER_not_PASS\t$n_filter"
  echo -e "genotypes_set_missing_low_DP_GQ\t$((m_after - m_before))"
  echo -e "on_kept_chromosomes_after_split\t$n_chrom"
  echo -e "removed_ambiguous_AT_CG\t$((n_chrom - n_noamb))"
  echo -e "removed_REF_not_matching_genome\t$((n_noamb - n_out))"
  echo -e "variants_out\t$n_out"
} > "${out%.vcf.gz}.harmonize_counts.tsv"
rm -rf "$tmpd"
log "cleaning done: $n_in variants in, $n_out kept (counts per step in $(basename "${out%.vcf.gz}").harmonize_counts.tsv)"
