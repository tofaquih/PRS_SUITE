#!/usr/bin/env bash
# BAM/CRAM -> genotypes at the given sites (score sites + PCA sites), through a
# whole-genome gVCF made once per input (Round 66, user decision):
#   1. whole-genome gVCF (GVCF_DIR/person.g.vcf.gz), made once and reused by every PRS:
#      chromosomes 1-22 (CHROMS) cut into equal pieces of GVCF_PIECE_MB (Round 75: whole
#      chromosomes left cores idle while chr1 finished), THREADS pieces at a time, each:
#        samtools view -u FILE PIECE     the reads of that piece (also counted by
#                                        samtools stats for the read QC, Round 71; a read
#                                        crossing a piece border is counted twice: a few
#                                        hundred reads in a genome, negligible)
#        bcftools mpileup -q CALL_MIN_MAPQ -Q CALL_MIN_BASEQ --gvcf 0,MIN_DP -t PIECE
#                                        pileup at every position of the piece (-t: only
#                                        its own positions, so pieces never overlap) with reads; reads with a
#                                        low mapping quality and bases with a low quality
#                                        are not counted (Round 71)
#        bcftools call -m -a FORMAT/GQ --gvcf 0,MIN_DP
#                                        variants (with GQ), and 0/0 stretches as reference
#                                        blocks, split where the depth crosses MIN_DP so a
#                                        block's DP (its lowest) holds for every site in it
#      the pieces joined in genome order with bcftools concat (a 0/0 block crossing a
#      border is two blocks: same genotypes); one sample -> named "person"
#      (not the read group's name, Round 63)
#      and read_qc.json (prs_helpers.py read_qc: samtools stats + idxstats), and
#      covered_regions.bed.gz: the gVCF records with FORMAT/DP >= MIN_DP as BED
#      (bcftools query; Round 76)
#   2. the genotypes at the sites from the gVCF (gvcf_at_sites, lib.sh): a site in a
#      0/0 block is 0/0 with the site's alleles, a site with no reads is missing
#      (genotypes below MIN_DP / MIN_GQ are set to missing in cleaning, 07)
# Several BAM/CRAM files must name one sample (@RG SM) or none: they are one person.
# GVCF_DIR is built under a lock (runs at the same time wait for it, Round 71).
# Standard tools only:
#   samtools quickcheck              file intact
#   samtools view -H / dict          CRAM: the sequences it was compressed against
#                                    (M5 checksums) compared with this FASTA's, chromosomes 1-22
# Usage: 03_call_genotypes_from_bam.sh OUT_VCF_GZ FASTA SITES_TSV_GZ GVCF_DIR BAM|CRAM [...]
#   SITES_TSV_GZ  CHROM POS REF,ALT (bgzipped, tabix-indexed, chromosome names as the FASTA)
#   GVCF_DIR      where the whole-genome gVCF is kept (data/work/CASE/inputs/LABEL/gvcf_KEY)
source "$(dirname "$0")/lib.sh"

out=$1; fasta=$2; sites=$3; gdir=$4; shift 4
need_file "$fasta.fai" "FASTA index (samtools faidx)"
need_file "$sites" "sites file"

# SN and M5 of chromosomes 1-22 from @SQ header lines (samtools view -H / samtools dict)
autosome_m5() {
  awk -F'\t' '/^@SQ/ {sn = ""; m = ""
    for (i = 2; i <= NF; i++) { if ($i ~ /^SN:/) sn = substr($i, 4); if ($i ~ /^M5:/) m = substr($i, 4) }
    c = sn; sub(/^chr/, "", c); if (c ~ /^([1-9]|1[0-9]|2[0-2])$/) print sn "\t" m}' | sort
}
fa_m5=$(samtools dict "$fasta" | autosome_m5)

# find_index FILE: the file's index (Round 63). htslib finds only some index names by
# itself; here NAME.cram.crai or NAME.crai (BAM: NAME.bam.bai, NAME.bai, .csi) is taken,
# or, when the folder holds this one CRAM (BAM) and a single index file under any
# name, that one (an index of another file is never taken). It is given to the tools
# explicitly (htslib's FILE##idx##INDEX form, read by samtools and bcftools alike).
find_index() {
  local f=$1 dir c exts cands=()
  dir=$(dirname "$f")
  if [[ $f == *.cram ]]; then exts=(crai); cands=("$f.crai" "${f%.cram}.crai")
  else exts=(bai csi); cands=("$f.bai" "${f%.bam}.bai" "$f.csi" "${f%.bam}.csi"); fi
  for c in "${cands[@]}"; do [[ -s $c ]] && { echo "$c"; return 0; }; done
  local found=() same=() e
  for e in "${exts[@]}"; do for c in "$dir"/*."$e"; do [[ -s $c ]] && found+=("$c"); done; done
  for c in "$dir"/*."${f##*.}"; do [[ -s $c ]] && same+=("$c"); done
  if (( ${#found[@]} == 1 && ${#same[@]} == 1 )); then echo "${found[0]}"; return 0; fi
  return 1
}

# hide_names: tool messages with the input files' paths replaced by "input file N"
hide_names() { python3 -c '
import sys
a = sys.argv[1:]; pairs = list(zip(a[0::2], a[1::2]))
for l in sys.stdin:
    for f, t in sorted(pairs, key=lambda x: -len(x[0])):
        l = l.replace(f, t)
    sys.stdout.write(l)' "${names_pairs[@]}"; }
names_pairs=()

rd_f=()         # each input file with its index (FILE##idx##INDEX)
rd_ref=()       # how samtools decodes it: "fasta" (our FASTA) or "own" (the CRAM's own reference by checksum)
rd_m5=()        # a CRAM made with another FASTA: its chromosomes' M5 (for the per-site check below)
rd_label=()
fi_n=0
for f in "$@"; do
  # messages name the file by number and type, not by its name (Round 63)
  fi_n=$((fi_n + 1)); kind=BAM; [[ $f == *.cram ]] && kind=CRAM; fl="input file $fi_n ($kind)"
  samtools quickcheck "$f" || die "$fl: not a readable BAM/CRAM (samtools quickcheck)"
  idx=$(find_index "$f") || die "$fl: no index found next to it (looked for <file>.$([[ $kind == CRAM ]] && echo "cram.crai, <file>.crai" || echo "bam.bai, <file>.bai, .csi"), or a single index file in a folder holding only this file); make one with: samtools index <file>"
  names_pairs+=("$f##idx##$idx" "$fl" "$idx" "the index of $fl" "$f" "$fl")
  file_m5=$(samtools view -H "$f" | autosome_m5)
  # same chromosome names as the FASTA (chr1 vs 1): the reads are read by chromosome name
  [[ $(cut -f1 <<< "$file_m5") == $(cut -f1 <<< "$fa_m5") ]] \
    || die "$fl: chromosome names differ from the genome FASTA (file: $(awk 'NR <= 3 {printf "%s ", $1}' <<< "$file_m5")...)"
  bad=""
  if [[ $f == *.cram ]]; then
    # chromosomes whose M5 is in both and differs; a chromosome without an M5 in the
    # CRAM cannot be checked (htslib then uses our FASTA for it)
    bad=$(join -t $'\t' <(echo "$file_m5") <(echo "$fa_m5") | awk -F'\t' '$2 != "" && $2 != $3 {printf "%s ", $1}')
    no_m5=$(awk -F'\t' '$2 == "" {printf "%s ", $1}' <<< "$file_m5")
    [[ -z $no_m5 ]] || log "$fl: no M5 checksum in its header for: $no_m5(cannot be checked; read with our FASTA)"
  fi
  rd_f+=("$f##idx##$idx"); rd_label+=("$fl")
  if [[ -z $bad ]]; then
    [[ $f == *.cram ]] && log "$fl: reference checked (M5 of chromosomes 1-22 match the genome FASTA)"
    rd_ref+=(fasta); rd_m5+=(""); continue
  fi
  # A CRAM made with another FASTA (Round 53, user approved): samtools decodes it with
  # the CRAM's own reference sequences, fetched by checksum (htslib REF_PATH: the local
  # cache first, then CRAM_REF_PATH, by default the EBI registry) and kept in REF_CACHE;
  # the reads are then called against our FASTA.
  log "$fl: made with another FASTA (M5 differs for: $bad); reading it with its own reference by checksum"
  mkdir -p "$CRAM_REF_CACHE"
  # fetch the CRAM's own chromosome sequences once, one by one with a log line, each
  # checked against its M5 (htslib would otherwise fetch them silently while reading)
  if [[ $CRAM_REF_PATH == *://* ]]; then
    while IFS=$'\t' read -r sn m5; do
      c="$CRAM_REF_CACHE/${m5:0:2}/${m5:2:2}/${m5:4}"   # htslib REF_CACHE layout (%2s/%2s/%s)
      [[ -s $c ]] && continue
      log "$sn: fetching its reference sequence ($m5) from ${CRAM_REF_PATH%%/%s*} (first time only)"
      mkdir -p "$(dirname "$c")"
      ct=$(mktemp "$c.tmp.XXXXXX")   # own temp file: runs at the same time never mix their downloads
      curl -fsS --retry 3 -o "$ct" "${CRAM_REF_PATH//%s/$m5}" || { rm -f "$ct"; die "$sn: could not download $m5 (curl failed; internet needed the first time)"; }
      [[ $(md5sum < "$ct" | cut -d' ' -f1) == "$m5" ]] || { rm -f "$ct"; die "$sn: downloaded sequence does not match its M5 $m5"; }
      mv -f "$ct" "$c"
    done < <(awk -F'\t' '$2 != ""' <<< "$file_m5")
  fi
  rd_ref+=(own); rd_m5+=("$file_m5")
done
export REF_CACHE="$CRAM_REF_CACHE/%2s/%2s/%s" REF_PATH="$CRAM_REF_CACHE/%2s/%2s/%s:$CRAM_REF_PATH"
# one person (Round 71): the files' read groups name one sample at most; mpileup would
# make one sample per name, and the run would stop later as "N people"
n_sm=$(for f in "$@"; do samtools view -H "$f" | awk -F'\t' '/^@RG/ {for (i = 2; i <= NF; i++) if ($i ~ /^SM:/) print substr($i, 4)}'; done | sort -u | wc -l)
(( n_sm <= 1 )) || die "the read files name $n_sm different samples in their read groups (@RG SM); upload one person's reads (if they are one person, give them one sample name: samtools addreplacerg / reheader)"

# ---- 1. the whole-genome gVCF, once per input (key: the files and the FASTA) ----
gvcf="$gdir/person.g.vcf.gz"
gkey=$(cache_key fasta="$fasta" CHROMS="$CHROMS" MIN_DP="$MIN_DP" CALL_MIN_MAPQ="$CALL_MIN_MAPQ" CALL_MIN_BASEQ="$CALL_MIN_BASEQ" -- "$@")
lock "$gdir.lock" "the whole-genome gVCF of these reads"
if [[ -s "$gdir/done.json" && $(cat "$gdir/done.json") == "$gkey" ]]; then
  log "whole-genome gVCF: already made for these files, reused"
else
  rm -rf "$gdir"; mkdir -p "$gdir/chr"
  p=$(chr_prefix "$fasta"); chroms=()
  for c in $CHROMS; do chroms+=("$p$c"); done
  [[ $GVCF_PIECE_MB =~ ^[0-9]*\.?[0-9]+$ ]] && awk -v m="$GVCF_PIECE_MB" 'BEGIN {exit !(int(m * 1000000) >= 1)}' \
    || die "GVCF_PIECE_MB='$GVCF_PIECE_MB': give the piece size in Mb (e.g. 10)"
  # pieces: CHROM START END (1-based, inclusive), GVCF_PIECE_MB each, in genome order
  mapfile -t pieces < <(awk -v want="${chroms[*]}" -v mb="$GVCF_PIECE_MB" '
    BEGIN {n = split(want, w, " "); for (i = 1; i <= n; i++) ord[w[i]] = i
           size = int(mb * 1000000)}
    $1 in ord {len[ord[$1]] = $2}
    END {for (i = 1; i <= n; i++) if (i in len) for (s = 1; s <= len[i]; s += size)
           print w[i] "\t" s "\t" (s + size - 1 < len[i] ? s + size - 1 : len[i])}' "$fasta.fai")
  (( ${#pieces[@]} )) || die "none of the chromosomes ($CHROMS) is in $fasta.fai"
  log "whole-genome gVCF: calling ${#chroms[@]} chromosomes in ${#pieces[@]} pieces of $GVCF_PIECE_MB Mb, $THREADS at a time (samtools view | bcftools mpileup + call; once per input file)"
  # call_piece N CHROM START END: one piece's gVCF; N.ok marks it done. Each input file's
  # reads come through samtools view into a named pipe (mkfifo) that bcftools mpileup
  # reads; every samtools is waited for, so a failed read is not taken for a
  # piece with no reads (if mpileup fails, the samtools still running are stopped).
  call_piece() {
    local r="$2:$3-$4" o="$gdir/chr/$1" i src=() pids=() opt ok=yes p
    for i in "${!rd_f[@]}"; do
      opt=(); [[ ${rd_ref[i]} == fasta ]] && opt=(-T "$fasta")
      mkfifo "$o.reads$i"; src+=("$o.reads$i")
      # the reads go to mpileup through the pipe and, on the way, to samtools stats
      { samtools view -u "${opt[@]}" "${rd_f[i]}" "$r" 2>> "$o.view.log" | tee "$o.reads$i" \
          | samtools stats - > "$o.stats$i" 2>> "$o.view.log"; } & pids+=($!)
    done
    bcftools mpileup -f "$fasta" -a AD,DP -q "$CALL_MIN_MAPQ" -Q "$CALL_MIN_BASEQ" --gvcf "0,$MIN_DP" -t "$r" "${src[@]}" -Ou 2> "$o.mpileup.log" \
      | bcftools call -m -a FORMAT/GQ --gvcf "0,$MIN_DP" -Oz -o "$o.raw.g.vcf.gz" 2> "$o.call.log" || ok=no
    if [[ $ok == no ]]; then for p in "${pids[@]}"; do kill "$p" 2>/dev/null || true; done; fi
    for p in "${pids[@]}"; do wait "$p" || ok=no; done
    rm -f "$o".reads*
    [[ $ok == yes ]] || return 1
    if [[ $(bcftools query -l "$o.raw.g.vcf.gz" | wc -l) == 1 ]]; then   # one person: named "person"
      echo person > "$o.name"
      bcftools reheader -s "$o.name" -o "$o.g.vcf.gz" "$o.raw.g.vcf.gz" 2>> "$o.call.log" || return 1
      rm -f "$o.raw.g.vcf.gz"
    else
      mv "$o.raw.g.vcf.gz" "$o.g.vcf.gz"
    fi
    touch "$o.ok"
  }
  # progress: a chromosome is logged once all its pieces are done
  report_done() {
    local c k all
    for c in "${chroms[@]}"; do
      if [[ -n ${reported[$c]:-} ]]; then continue; fi
      all=yes
      for k in "${!pieces[@]}"; do
        if [[ ${pieces[k]%%$'\t'*} == "$c" && ! -e "$gdir/chr/$k.ok" ]]; then all=no; break; fi
      done
      if [[ $all == yes ]]; then
        reported[$c]=1; log "whole-genome gVCF: $c done ($(ls "$gdir"/chr/*.ok | wc -l)/${#pieces[@]} pieces)"
      fi
    done
    return 0
  }
  declare -A reported=()
  for k in "${!pieces[@]}"; do
    while (( $(jobs -rp | wc -l) >= THREADS )); do wait -n || true; report_done; done
    IFS=$'\t' read -r pc ps pe <<< "${pieces[k]}"
    call_piece "$k" "$pc" "$ps" "$pe" &
  done
  wait
  report_done
  for k in "${!pieces[@]}"; do
    o="$gdir/chr/$k"
    if [[ ! -e "$o.ok" ]]; then
      { cat "$o.view.log" "$o.mpileup.log" "$o.call.log" 2>/dev/null | grep -v '^\[mpileup\] maximum number\|^\[mpileup\] [0-9]* samples in\|^Note:' | hide_names | tail -15 >&2; } || true
      die "whole-genome gVCF: piece ${pieces[k]//$'\t'/ } failed (samtools/bcftools messages are above)"
    fi
  done
  parts=(); for k in "${!pieces[@]}"; do parts+=("$gdir/chr/$k.g.vcf.gz"); done
  bcftools concat "${parts[@]}" -Oz -o "$gvcf" 2> "$gdir/concat.log" \
    || { tail -15 "$gdir/concat.log" >&2; die "bcftools could not join the pieces' gVCFs"; }
  index_vcf "$gvcf"
  # read QC (Round 71): the chromosomes' samtools stats, and samtools idxstats of each file
  # (mapped/unmapped reads, X and Y for the sex); idxstats that cannot be read are left out
  idxs=()
  for i in "${!rd_f[@]}"; do
    samtools idxstats "${rd_f[i]}" > "$gdir/idxstats$i.tsv" 2>/dev/null && idxs+=("$gdir/idxstats$i.tsv") || rm -f "$gdir/idxstats$i.tsv"
  done
  python3 "$PIPELINE_DIR/prs_helpers.py" read_qc "$gdir/read_qc.json" "$fasta.fai" "$gdir"/chr/*.stats* -- "${idxs[@]}"
  rm -rf "$gdir/chr" "$gdir/concat.log" "$gdir"/idxstats*.tsv
  echo "$gkey" > "$gdir/done.json"      # written last: marks the gVCF as complete
  log "whole-genome gVCF written: $(bcftools index -n "$gvcf") records ($(du -h "$gvcf" | cut -f1))"
fi
# the regions the reads cover with depth >= MIN_DP (Round 76): the gVCF's 0/0 blocks and
# variants carry FORMAT/DP (a block's lowest), written as BED by bcftools; also made for
# a gVCF made before this round
if [[ ! -s "$gdir/covered_regions.bed.gz" ]]; then
  bcftools query -i "FMT/DP>=$MIN_DP" -f '%CHROM\t%POS0\t%END\n' "$gvcf" | bgzip > "$gdir/covered_regions.tmp.bed.gz"
  mv -f "$gdir/covered_regions.tmp.bed.gz" "$gdir/covered_regions.bed.gz"
  log "covered regions (depth >= $MIN_DP): $(zcat "$gdir/covered_regions.bed.gz" | wc -l) regions"
fi
unlock "$gdir.lock"

# ---- 2. the genotypes at the sites ----
# A CRAM made with another FASTA: sites where our FASTA's base differs from the CRAM's
# reference are left out and listed (its reads carry the other base there)
sites_use=$sites
rm -f "$out.reference_differences.tsv"
for i in "${!rd_f[@]}"; do
  [[ ${rd_ref[i]} == own ]] || continue
  fl=${rd_label[i]}
  echo "${rd_m5[i]}" > "$out.m5.tsv"
  python3 - "$sites_use" "$CRAM_REF_CACHE" "$out.reference_differences.tsv" "$out.sites_same.tsv" "$out.m5.tsv" "$CRAM_REF_PATH" <<'EOF'
import gzip, os, sys
sites, cache, diff_out, keep_out, m5f, ref_path = sys.argv[1:]
def seq_file(m):   # htslib keeps sequences fetched from a URL in the cache; a local REF_PATH is read in place
    for f in [os.path.join(cache, m[:2], m[2:4], m[4:])] + ([ref_path.replace("%s", m)] if "://" not in ref_path else []):
        if os.path.exists(f):
            return open(f, "rb")
    sys.exit(f"reference sequence {m} not found in {cache} or {ref_path}")
m5 = dict((l.rstrip("\n").split("\t") + [""])[:2] for l in open(m5f) if l.strip())
files = {}
new = not os.path.exists(diff_out)
with gzip.open(sites, "rt") as fi, open(diff_out, "a") as fd, open(keep_out, "w") as fk:
    if new:
        fd.write("chrom\tpos\tour_fasta\tcram_reference\n")
    for l in fi:
        c, p, al = l.rstrip("\n").split("\t")[:3]
        ref = al.split(",")[0].upper(); p = int(p)
        if not m5.get(c):   # no M5 for this chromosome in the CRAM: nothing to compare against
            fk.write(l); continue
        if c not in files:
            files[c] = seq_file(m5[c])
        files[c].seek(p - 1); theirs = files[c].read(len(ref)).decode().upper()
        if theirs == ref:
            fk.write(l)
        else:
            fd.write(f"{c}\t{p}\t{ref}\t{theirs}\n")
EOF
  n_diff=$(tail -n +2 "$out.reference_differences.tsv" | wc -l)
  log "$fl: $n_diff sites where our FASTA and the CRAM's reference differ, left out (listed in $(basename "$out").reference_differences.tsv)"
  bgzip -f -c "$out.sites_same.tsv" > "$out.sites_same$i.tsv.gz" && tabix -f -s1 -b2 -e2 "$out.sites_same$i.tsv.gz"
  sites_use="$out.sites_same$i.tsv.gz"
done

log "genotypes at $(zcat "$sites_use" | wc -l) sites from the whole-genome gVCF (bcftools merge --gvcf)"
gvcf_at_sites "$gvcf" "$fasta" "$sites_use" "$out"
rm -f "$out.m5.tsv" "$out.sites_same"*
log "wrote $(basename "$out")"
