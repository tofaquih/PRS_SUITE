#!/usr/bin/env bash
# Covered regions of a sequencing run, as a BED file (outside the pipeline; Round 76).
# Made for an exome VCF whose capture BED is unknown: the regions the person's own
# FASTQ reads cover well are used as its CAPTURE_BED (test, user decision).
#
#   1. the FASTQ files aligned to the genome (the pipeline's 02_align_fastq.sh:
#      bwa mem, all lanes paired by name, duplicates marked)
#   2. depth at every position of chromosomes 1-22 (samtools depth; reads with mapping
#      quality >= MIN_MAPQ, bases with quality >= MIN_BASEQ, duplicates not counted)
#   3. positions with depth >= MIN_DEPTH joined into regions; regions closer than
#      MERGE_GAP bp joined; regions shorter than MIN_LEN bp dropped
#
# Usage (in the image, from ~/prs_test):
#   docker run --rm -v $HOME/prs_test/data:/app/data -v $HOME/prs_test/reference:/app/reference \
#     -v $HOME/prs_test/tools:/app/tools prs_estimate \
#     bash /app/tools/fastq_coverage_bed.sh OUT_DIR BUILD FASTQ [FASTQ ...]
#   OUT_DIR  e.g. /app/data/uploads/case004/coverage
#   BUILD    GRCh38 or GRCh37 (the build of the VCF the BED is for; its FASTA needs a bwa index)
#   FASTQ    every R1 and R2 file
# Settings (-e NAME=VALUE): THREADS (2), MIN_DEPTH (10, the pipeline's MIN_DP),
#   MIN_MAPQ (20), MIN_BASEQ (20), MERGE_GAP (30), MIN_LEN (20)
#
# Writes into OUT_DIR:
#   covered.bed          chromosome names as the FASTA (GRCh38: chr1 ...)
#   covered.nochr.bed    the same without "chr" (for a VCF named 1, 2, ...)
#   covered_summary.txt  regions, bases covered, depth
#   aligned.bam (+ .bai) the alignment (delete it when not needed: several GB)
source /app/pipeline/lib.sh

(( $# >= 3 )) || die "usage: fastq_coverage_bed.sh OUT_DIR BUILD FASTQ [FASTQ ...]"
outd=$1; build=$2; shift 2
: "${MIN_DEPTH:=10}" "${MIN_MAPQ:=20}" "${MIN_BASEQ:=20}" "${MERGE_GAP:=30}" "${MIN_LEN:=20}"
case $build in GRCh37|GRCh38) ;; *) die "BUILD must be GRCh37 or GRCh38 (got '$build')" ;; esac
fasta=$(build_var FASTA "$build")
need_file "$fasta.fai" "$build genome FASTA + .fai"
for f in "$@"; do need_file "$f" "FASTQ file"; done
mkdir -p "$outd"
bam="$outd/aligned.bam"

# 1. alignment (skipped when a finished one is there: aligned.bam.bai is written last)
if [[ -s $bam.bai ]]; then
  log "alignment: found $bam, reused"
else
  log "aligning $# FASTQ files to $build ($THREADS threads; this is the slow step)"
  bash /app/pipeline/02_align_fastq.sh "$bam" person "$fasta" "$@"
fi

# 2-3. depth >= MIN_DEPTH on chromosomes 1-22 -> regions
p=$(chr_prefix "$fasta")
awk -v p="$p" 'BEGIN {OFS = "\t"; for (i = 1; i <= 22; i++) want[p i] = 1} $1 in want {print $1, 0, $2}' "$fasta.fai" > "$outd/autosomes.bed"
log "depth >= $MIN_DEPTH (mapping quality >= $MIN_MAPQ, base quality >= $MIN_BASEQ) on chromosomes 1-22"
tmp=$(mktemp "$outd/covered.XXXXXX")
samtools depth -@ "$THREADS" -q "$MIN_BASEQ" -Q "$MIN_MAPQ" -G UNMAP,SECONDARY,QCFAIL,DUP \
    -b "$outd/autosomes.bed" "$bam" \
  | awk -v min="$MIN_DEPTH" -v gap="$MERGE_GAP" -v minlen="$MIN_LEN" -v sumf="$tmp.sum" '
      BEGIN {OFS = "\t"}
      function flush() { if (c != "" && e - s + 1 >= minlen) {print c, s - 1, e; n++; bp += e - s + 1; dsum += d; dn += k} }
      $3 >= min {
        if ($1 == c && $2 - e <= gap + 1) { e = $2 }
        else { flush(); c = $1; s = $2; e = $2; d = 0; k = 0 }
        d += $3; k++
      }
      END {flush(); printf "%d\t%d\t%.1f\n", n, bp, (dn ? dsum / dn : 0) > sumf}' > "$tmp"
read -r n bp mean < "$tmp.sum"
mv "$tmp" "$outd/covered.bed"
sed 's/^chr//' "$outd/covered.bed" > "$outd/covered.nochr.bed"
rm -f "$tmp.sum" "$outd/autosomes.bed"
{
  echo "build                 $build"
  echo "settings              MIN_DEPTH=$MIN_DEPTH MIN_MAPQ=$MIN_MAPQ MIN_BASEQ=$MIN_BASEQ MERGE_GAP=$MERGE_GAP MIN_LEN=$MIN_LEN"
  echo "regions               $n"
  echo "bases covered         $bp ($(awk -v b="$bp" 'BEGIN {printf "%.1f", b / 1e6}') Mb)"
  echo "mean depth          $mean (at the positions with depth >= MIN_DEPTH)"
  echo "(an exome capture is usually 35-65 Mb; a whole genome about 2,900 Mb)"
} > "$outd/covered_summary.txt"
cat "$outd/covered_summary.txt" >&2
log "wrote $outd/covered.bed and covered.nochr.bed"
