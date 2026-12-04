#!/usr/bin/env bash
# FASTQ -> sorted, duplicate-marked, indexed BAM on the given genome.
# Usage: 02_align_fastq.sh OUT_BAM SAMPLE_NAME FASTA R1.fastq.gz [R2.fastq.gz]
# Needs bwa index files next to FASTA (run once: bwa index <fasta>).
source "$(dirname "$0")/lib.sh"

out_bam=$1; sample=$2; fasta=$3; r1=$4; r2=${5:-}
need_file "$fasta.bwt" "bwa index of $fasta: run 'bwa index $fasta' once"
tmp="${out_bam%.bam}.tmp"

if [[ -n $r2 ]]; then log "aligning 2 FASTQ files (paired) with bwa mem"; else log "aligning 1 FASTQ file with bwa mem"; fi
# the tools' messages (bwa prints its whole command, with the file names) go to a log
# file, shown only on failure (Round 63)
{ bwa mem -t "$THREADS" -R "@RG\tID:$sample\tSM:$sample" "$fasta" "$r1" $r2 \
  | samtools fixmate -m - - \
  | samtools sort -@ "$THREADS" -o "$tmp.sorted.bam" -; } 2> "$tmp.align.log" \
  || { tail -20 "$tmp.align.log" >&2; die "alignment failed (bwa mem / samtools)"; }
samtools markdup -@ "$THREADS" "$tmp.sorted.bam" "$out_bam" 2> "$tmp.markdup.log" \
  || { tail -20 "$tmp.markdup.log" >&2; die "samtools markdup failed"; }
samtools index "$out_bam"
rm -f "$tmp.sorted.bam" "$tmp.align.log" "$tmp.markdup.log"
log "wrote $(basename "$out_bam")"
