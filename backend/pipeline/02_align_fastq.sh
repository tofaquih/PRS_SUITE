#!/usr/bin/env bash
# FASTQ -> sorted, duplicate-marked, indexed BAM on the given genome.
# Usage: 02_align_fastq.sh OUT_BAM SAMPLE_NAME FASTA FASTQ [FASTQ ...]
#   one file                 single-end reads
#   R1 and R2 files          paired-end; several lanes: give every R1 and R2 file.
#                            Files are paired by name (R1/R2 or _1/_2 before the
#                            extension, e.g. x_L001_R1_001.fastq.gz with
#                            x_L001_R2_001.fastq.gz); every R1 needs its R2 (Round 71).
#   two files without R1/R2 in the names: taken as R1, R2 in the order given.
# Lanes are read one after another (zcat -f), so the reads of every lane are aligned
# as one sample with one read group.
# Needs bwa index files next to FASTA (run once: bwa index <fasta>).
# Writes OUT_BAM (+ .bai) and OUT_BAM without .bam + .flagstat.json (read counts).
source "$(dirname "$0")/lib.sh"

out_bam=$1; sample=$2; fasta=$3; shift 3
(( $# >= 1 )) || die "no FASTQ file given"
need_file "$fasta.bwt" "bwa index of $fasta: run 'bwa index $fasta' once"
tmp="${out_bam%.bam}.tmp"

# pair the files: prints "R1<TAB>R2" lines (R2 empty for single-end); stops with a
# message (files named by number, not by name) when they do not pair up
pairs=$(python3 - "$@" <<'EOF'
import os, re, sys
files = sys.argv[1:]
tag = re.compile(r"(?<=[._-])(R?)([12])(?=(_\d+)?\.(fastq|fq)(\.gz)?$)", re.I)
def key(f):
    b = os.path.basename(f)
    m = tag.search(b)
    return (None, None) if not m else (os.path.join(os.path.dirname(f), b[:m.start()] + "#" + b[m.end():]), m.group(2))
keys = [key(f) for f in files]
num = {f: i + 1 for i, f in enumerate(files)}
if len(files) == 1:
    print(files[0] + "\t"); sys.exit()
if any(k is None for k, _ in keys):
    if len(files) == 2:   # two files without R1/R2 in the names: R1, R2 as given
        print(files[0] + "\t" + files[1]); sys.exit()
    bad = [str(num[f]) for f, (k, _) in zip(files, keys) if k is None]
    sys.exit(f"FASTQ: {len(files)} files, and file(s) {', '.join(bad)} have no R1/R2 (or _1/_2) in the name: "
             "cannot tell which reads are pairs")
groups = {}
for f, (k, r) in zip(files, keys):
    groups.setdefault(k, {}).setdefault(r, []).append(f)
bad = [g for g in groups.values() if sorted(g) != ["1", "2"] or len(g["1"]) != 1 or len(g["2"]) != 1]
if bad:
    sys.exit("FASTQ: the files do not pair up as R1/R2 (each R1 needs exactly one R2 with the same name "
             f"otherwise): files {', '.join(str(num[f]) for g in bad for fs in g.values() for f in fs)}")
for k in sorted(groups):
    print(groups[k]["1"][0] + "\t" + groups[k]["2"][0])
EOF
) || die "FASTQ files could not be paired (see above)"
r1s=(); r2s=()
while IFS=$'\t' read -r a b; do r1s+=("$a"); [[ -n $b ]] && r2s+=("$b"); done <<< "$pairs"

if (( ${#r2s[@]} )); then log "aligning ${#r1s[@]} pair(s) of FASTQ files (paired-end) with bwa mem"
else log "aligning 1 FASTQ file (single-end) with bwa mem"; fi
# the tools' messages (bwa prints its whole command, with the file names) go to a log
# file, shown only on failure (Round 63)
# the lanes come as process substitutions written in the bwa command itself (one made
# in an assignment is closed before bwa could read it)
align() {
  bwa mem -t "$THREADS" -R "@RG\tID:$sample\tSM:$sample" "$fasta" "$@" \
  | samtools fixmate -m - - \
  | samtools sort -@ "$THREADS" -o "$tmp.sorted.bam" -
}
if (( ${#r2s[@]} )); then align <(zcat -f "${r1s[@]}") <(zcat -f "${r2s[@]}") 2> "$tmp.align.log"
else align <(zcat -f "${r1s[@]}") 2> "$tmp.align.log"; fi \
  || { tail -20 "$tmp.align.log" >&2; die "alignment failed (bwa mem / samtools)"; }
samtools markdup -@ "$THREADS" "$tmp.sorted.bam" "$out_bam" 2> "$tmp.markdup.log" \
  || { tail -20 "$tmp.markdup.log" >&2; die "samtools markdup failed"; }
samtools index "$out_bam"
# read counts for the sample QC (Round 71): total, mapped, properly paired, duplicates
samtools flagstat -@ "$THREADS" "$out_bam" | python3 -c '
import json, re, sys
d = {}
for l in sys.stdin:
    m = re.match(r"(\d+) \+ \d+ (.+?)( \(|$)", l.strip())
    if m:
        d[m.group(2).strip()] = int(m.group(1))
tot = d.get("in total", 0) - d.get("secondary", 0) - d.get("supplementary", 0)
pp = d.get("paired in sequencing", 0)
json.dump({"source": "samtools flagstat of the alignment", "reads": tot,
           "mapped_fraction": round((d.get("mapped", 0) - d.get("secondary", 0) - d.get("supplementary", 0)) / tot, 4) if tot else None,
           "properly_paired_fraction": round(d.get("properly paired", 0) / pp, 4) if pp else None,
           "duplicate_fraction": round(d.get("duplicates", 0) / tot, 4) if tot else None}, sys.stdout, indent=2)
' > "${out_bam%.bam}.flagstat.json"
rm -f "$tmp.sorted.bam" "$tmp.align.log" "$tmp.markdup.log"
log "wrote $(basename "$out_bam")"
