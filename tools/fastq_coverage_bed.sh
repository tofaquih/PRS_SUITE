#!/usr/bin/env bash
# Covered regions of one person's FASTQ reads, as a BED file. Separate script: it does
# not run the PRS pipeline (Round 76, user request). Standard tools only:
#   bwa mem | samtools fixmate -m | samtools sort
#                                        align R1/R2 to the genome (as the pipeline's 02)
#   samtools markdup, samtools index     mark duplicates (not counted in the depth)
#   bcftools mpileup --gvcf | bcftools call --gvcf
#                                        per chromosome 1-22 (THREADS at a time):
#                                        records with FORMAT/DP, 0/0 blocks split at MIN_DP
#   bcftools concat                      the chromosomes joined
#   bcftools query -i 'FMT/DP>=MIN_DP'   the records with depth >= MIN_DP as BED
#
# Usage (in the image, from the host):
#   docker run --rm -v $HOME/prs_test/data:/app/data -v $HOME/prs_test/reference:/app/reference \
#     -v $HOME/prs_test/tools:/app/tools prs_estimate \
#     bash /app/tools/fastq_coverage_bed.sh OUT_DIR BUILD R1.fastq.gz R2.fastq.gz [THREADS]
#   BUILD    GRCh38 (hg38.fa, has a bwa index) or GRCh37
#   THREADS  default 4
# Settings (-e NAME=VALUE): MIN_DP (10), MIN_MAPQ (20), MIN_BASEQ (20)
# Writes into OUT_DIR: covered_regions.bed.gz (chromosome names as the FASTA),
#   person.g.vcf.gz (+ .tbi), aligned.bam (+ .bai; several GB, delete when done).
# A step already done (its output there) is not redone.
set -euo pipefail
(( $# >= 4 )) || { sed -n '2,22p' "$0"; exit 1; }
out=$1; build=$2; r1=$3; r2=$4; threads=${5:-4}
source /app/pipeline/config.sh
: "${MIN_DP:=10}" "${MIN_MAPQ:=20}" "${MIN_BASEQ:=20}"
case $build in GRCh38) fasta=$FASTA_GRCh38 ;; GRCh37) fasta=$FASTA_GRCh37 ;; *) echo "BUILD must be GRCh38 or GRCh37" >&2; exit 1 ;; esac
for f in "$fasta.fai" "$fasta.bwt" "$r1" "$r2"; do [[ -s $f ]] || { echo "missing: $f" >&2; exit 1; }; done
mkdir -p "$out"
say() { echo "[$(date '+%F %T')] $*" >&2; }

if [[ ! -s $out/aligned.bam.bai ]]; then
  say "aligning to $build with bwa mem ($threads threads)"
  bwa mem -t "$threads" -R '@RG\tID:person\tSM:person' "$fasta" "$r1" "$r2" 2> "$out/bwa.log" \
    | samtools fixmate -m - - \
    | samtools sort -@ "$threads" -o "$out/sorted.bam" -
  samtools markdup -@ "$threads" "$out/sorted.bam" "$out/aligned.bam" 2> "$out/markdup.log"
  rm -f "$out/sorted.bam"
  samtools index "$out/aligned.bam"
fi

if [[ ! -s $out/person.g.vcf.gz.tbi ]]; then
  say "gVCF of chromosomes 1-22, $threads at a time (bcftools mpileup + call)"
  chroms=$(cut -f1 "$fasta.fai" | grep -E '^(chr)?([1-9]|1[0-9]|2[0-2])$')   # 1-22 as named in the FASTA, in its order
  mkdir -p "$out/chr"
  echo "$chroms" | xargs -P "$threads" -I{} sh -c "
    bcftools mpileup -f '$fasta' -a AD,DP -q $MIN_MAPQ -Q $MIN_BASEQ --gvcf 0,$MIN_DP -r {} '$out/aligned.bam' -Ou 2>> '$out/chr/{}.log' \
      | bcftools call -m --gvcf 0,$MIN_DP -Oz -o '$out/chr/{}.g.vcf.gz' 2>> '$out/chr/{}.log' && echo '  {} done' >&2"
  bcftools concat $(for c in $chroms; do echo "$out/chr/$c.g.vcf.gz"; done) -Oz -o "$out/person.g.vcf.gz"
  tabix -f -p vcf "$out/person.g.vcf.gz"
  rm -rf "$out/chr"
fi

say "covered regions: gVCF records with depth >= $MIN_DP"
bcftools query -i "FMT/DP>=$MIN_DP" -f '%CHROM\t%POS0\t%END\n' "$out/person.g.vcf.gz" | bgzip > "$out/covered_regions.bed.gz"
say "wrote $out/covered_regions.bed.gz: $(zcat "$out/covered_regions.bed.gz" | wc -l) regions, $(zcat "$out/covered_regions.bed.gz" | awk '{s += $3 - $2} END {printf "%.1f", s / 1e6}') Mb"
