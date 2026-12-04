#!/usr/bin/env bash
# Shared helpers. Sourced by every step.
set -euo pipefail

PIPELINE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$PIPELINE_DIR/config.sh"

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" >&2; }
die() { log "ERROR: $*"; exit 1; }
need_file() { [[ -s "$1" ]] || die "missing file: $1 ($2)"; }

# step N TOTAL TEXT: one progress line per step, e.g.
#   [2026-12-02 16:47:23] [######--------------] step 3/10  cleaning the genotypes
step() {
  local n=$1 t=$2; shift 2
  local w=20 f=$(( n * 20 / t )) bar=""
  bar=$(printf '%*s' "$f" '' | tr ' ' '#')$(printf '%*s' $(( w - f )) '' | tr ' ' '-')
  log "[$bar] step $n/$t  $*"
}

# METHODS (config.sh, Round 74) checked and split. Sets two globals:
#   ours_methods  our method's names in METHODS, comma-separated, in the given order
#   run_pgsc      yes if PGSC_EMP_NearestPop is in METHODS
# The settings METHOD and ADJUST (before Round 74) are refused with the new name.
OUR_METHODS="FullAdj_Global FullAdj_MiddleEast Unadjusted_Global Unadjusted_MiddleEast MidEastOnlyAdj_MiddleEast"
ALL_METHODS="$OUR_METHODS PGSC_EMP_NearestPop"
parse_methods() {
  [[ -z ${METHOD:-} && -z ${ADJUST:-} ]] \
    || die "METHOD and ADJUST are replaced by METHODS (Round 74), e.g. METHODS=FullAdj_Global,FullAdj_MiddleEast,PGSC_EMP_NearestPop"
  local v out=() seen=" " IFS=,
  run_pgsc=no
  for v in $METHODS; do
    [[ -n $v ]] || continue
    [[ $seen == *" $v "* ]] && die "METHODS: '$v' is listed twice"
    seen+="$v "
    case " $OUR_METHODS " in
      *" $v "*) out+=("$v") ;;
      *) [[ $v == PGSC_EMP_NearestPop ]] && run_pgsc=yes \
           || die "METHODS: unknown method '$v' (use one or more of: ${ALL_METHODS// /, }; comma-separated)" ;;
    esac
  done
  ours_methods="${out[*]}"
  [[ -n $ours_methods || $run_pgsc == yes ]] || die "METHODS is empty (use one or more of: ${ALL_METHODS// /, })"
}

# Index a bgzipped VCF (overwrite existing index).
index_vcf() { bcftools index -f -t "$1"; }

# Substitute {CHR} in a pattern.
chr_path() { echo "${1//\{CHR\}/$2}"; }

# Value of a per-build setting, e.g. build_var FASTA GRCh38 -> $FASTA_GRCh38
build_var() { local n="${1}_${2}"; echo "${!n:-}"; }

# "chr" if the FASTA names its chromosomes chr1.., empty if 1..
# (decided from the first contig in the .fai; works whatever chromosomes exist)
chr_prefix() {
  if awk 'NR == 1 {c = /^chr/} END {exit !c}' "$1.fai"; then echo chr; else echo ""; fi
}

# first_file PATTERN...: the first existing file the shell patterns name (sorted);
# fails (status 1, no output) when there is none. No "ls | head": under pipefail an
# early-closed pipe can end a script silently (Round 59).
first_file() { local f; for f in "$@"; do [[ -e $f ]] && { echo "$f"; return 0; }; done; return 1; }

# valid_name VALUE WHAT: CASE, LABEL, PRS_ID and RUN_TAG are folder names: letters,
# digits, _ . - only (no "/", no "..", no quotes: they become paths, Round 71)
valid_name() {
  [[ $1 =~ ^[A-Za-z0-9_.-]+$ && $1 != . && $1 != .. ]] || die "$2 '$1': use letters, digits, _ . - only"
}

# json_get FILE KEY...: a value from a JSON file (nested keys; a list one per line;
# null -> empty). Paths go in as arguments, never into the Python code (Round 71).
json_get() {
  python3 -c 'import json, sys
v = json.load(open(sys.argv[1]))
for k in sys.argv[2:]:
    v = v.get(k) if isinstance(v, dict) else None
print("\n".join(map(str, v)) if isinstance(v, list) else ("" if v is None else v))' "$@"
}

# ---- caches and locks (Round 71) ----
# cache_key NAME=VALUE... -- FILE...: the JSON key of a cached step: the settings given,
# and each file's path, size and modification time (a PLINK prefix: its .bed/.bim/.fam),
# so a file replaced under the same name is never mistaken for the old one.
cache_key() { python3 "$PIPELINE_DIR/prs_helpers.py" cache_key "$@"; }
# key_hash KEY: 12 letters naming the folder that holds a step made with KEY; folders of
# other keys are never touched, so runs with other files or settings can run at once.
key_hash() { printf '%s' "$1" | md5sum | cut -c1-12; }

# lock FILE WHAT / unlock FILE: an exclusive lock (flock) on FILE, waited for, so runs at
# the same time never build the same folder twice or read one half made. Released by
# unlock or when the script ends.
declare -A _LOCK_FD=()
lock() {
  local f=$1 what=$2 fd
  mkdir -p "$(dirname "$f")"
  exec {fd}>>"$f"
  if ! flock -n "$fd"; then
    log "waiting: another run is using $what"
    flock "$fd"
    log "going on: $what is free"
  fi
  _LOCK_FD[$f]=$fd
}
unlock() {
  local fd=${_LOCK_FD[$1]:-}
  [[ -n $fd ]] || return 0
  flock -u "$fd"; exec {fd}>&-
  unset "_LOCK_FD[$1]"
}

# genotype_qc IN OUT: FILTER and genotype quality (Round 71): records whose FILTER is not
# PASS or "." removed (VCF_REQUIRE_PASS=yes); genotypes with FORMAT/DP < MIN_DP or
# FORMAT/GQ < MIN_GQ set to missing (only the fields the file has; a missing value passes).
# Prints "removed_records missing_before missing_after".
genotype_qc() {
  local in=$1 out=$2 hdr expr="" fopt=() n_in n_kept m0 m1
  hdr=$(bcftools view -h "$in")
  [[ $VCF_REQUIRE_PASS == yes ]] && fopt=(-f 'PASS,.')
  [[ $VCF_REQUIRE_PASS == yes || $VCF_REQUIRE_PASS == no ]] || die "VCF_REQUIRE_PASS must be yes or no"
  grep -q '^##FORMAT=<ID=DP,' <<< "$hdr" && expr="FMT/DP<$MIN_DP"
  grep -q '^##FORMAT=<ID=GQ,' <<< "$hdr" && expr="${expr:+$expr || }FMT/GQ<$MIN_GQ"
  if [[ -n $expr ]]; then
    bcftools view "${fopt[@]}" "$in" -Ou | bcftools filter -S . -e "$expr" -Ob -o "$out"
  else
    bcftools view "${fopt[@]}" "$in" -Ob -o "$out"
  fi
  n_in=$(bcftools view -H "$in" | wc -l); n_kept=$(bcftools view -H "$out" | wc -l)
  m0=$(bcftools view -H "${fopt[@]}" -i 'GT="mis"' "$in" | wc -l)
  m1=$(bcftools view -H -i 'GT="mis"' "$out" | wc -l)
  echo "$((n_in - n_kept)) $m0 $m1"
}

# ---- gVCF (Round 66) ----
# is_gvcf VCF: true when the file has 0/0 reference blocks (a record with INFO/END
# and a 0/0 genotype), as gVCFs from bcftools, GATK or DRAGEN have. Stops at the
# first block: head closes the pipe early, so pipefail is off in that subshell (Round 59).
is_gvcf() {
  local f=$1 n
  [[ $(bcftools view -h "$f" | grep -c '^##INFO=<ID=END,') -gt 0 ]] || return 1
  n=$(set +o pipefail; bcftools query -i 'INFO/END>0 && GT="RR"' -f 'x\n' "$f" 2>/dev/null | head -1)
  [[ $n == x ]]
}

# gvcf_at_sites GVCF FASTA SITES_TSV_GZ OUT_VCF_GZ: one record per site from a gVCF
# (indexed), with bcftools merge --gvcf against the sites written as a VCF:
#   a site inside a 0/0 block        -> 0/0, with the site's REF and ALT
#   a site with a variant record     -> that record (its alleles merged with the site's)
#   a site with no record (no reads) -> missing (./.)
# SITES_TSV_GZ: CHROM POS REF,ALT, chromosome names as the FASTA's. Only the gVCF records
# overlapping the sites are read (bcftools view -R); its chromosome names are changed
# to the FASTA's (1 <-> chr1); after splitting (bcftools norm -m -any) the records with
# a symbolic or no ALT (<*>, <NON_REF>, *, .) are dropped.
gvcf_at_sites() {
  local g=$1 fa=$2 s=$3 out=$4 t p gp
  t=$(mktemp -d "$out.tmp.XXXXXX")
  p=$(chr_prefix "$fa")
  # the gVCF's chromosome naming, from its first contig header line (default: the FASTA's)
  gp=$(bcftools view -h "$g" | awk -v p="$p" '/^##contig=<ID=/ && !d {d = 1; x = ($0 ~ /^##contig=<ID=chr/) ? "chr" : ""} END {print d ? x : p}')
  zcat "$s" | awk -v gp="$gp" 'BEGIN {OFS = "\t"} {c = $1; sub(/^chr/, "", c); print gp c, $2}' > "$t/pos_g.tsv"
  zcat "$s" | cut -f1,2 > "$t/pos.tsv"
  for c in $CHROMS; do echo "$gp$c $p$c"; done > "$t/rename.txt"
  { bcftools view -R "$t/pos_g.tsv" "$g" -Ou \
      | bcftools annotate --rename-chrs "$t/rename.txt" -Ob -o "$t/g.bcf"; } 2> "$t/view.log" \
    || { tail -20 "$t/view.log" >&2; die "bcftools could not read the gVCF at the sites"; }
  bcftools index -f "$t/g.bcf"
  # the sites as a VCF with one sample (genotype missing), contigs from the FASTA index
  { printf '##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    awk '{print "##contig=<ID=" $1 ",length=" $2 ">"}' "$fa.fai"
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t__sites__\n'
    zcat "$s" | awk -F'\t' 'BEGIN {OFS = "\t"} {i = index($3, ","); print $1, $2, ".", substr($3, 1, i - 1), substr($3, i + 1), ".", ".", ".", "GT", "./."}'
  } | bgzip > "$t/sites.vcf.gz"
  tabix -f -p vcf "$t/sites.vcf.gz"
  { bcftools merge -g "$fa" "$t/g.bcf" "$t/sites.vcf.gz" -Ou \
      | bcftools view -T "$t/pos.tsv" -s ^__sites__ -Ou \
      | bcftools norm -m -any -Ou \
      | bcftools view -e 'ALT~"^<" || ALT="*" || ALT="."' -Oz -o "$out"; } 2> "$t/merge.log" \
    || { tail -20 "$t/merge.log" >&2; die "bcftools could not take the genotypes at the sites from the gVCF"; }
  index_vcf "$out"
  rm -rf "$t"
}

# ---- plink2 and the PCA (used by run_pipeline.sh and 12_score_prs.sh) ----
MAXLEN=100   # user decision: allele length limit 100 (longer alleles get no variant ID)
# PCA variant IDs (SNPs only): CHROM:POS:allele1:allele2, alleles in alphabetical order
PCA_IDS=(--set-all-var-ids '@:#:$1:$2' --new-id-max-allele-len "$MAXLEN" missing --output-chr 26)

# plink_log LOGFILE args...: run plink2, keep its output, show it on failure
plink_log() {
  local lf=$1; shift
  plink2 "$@" > "$lf" 2>&1 || { cat "$lf" >&2; die "plink2 failed ($(basename "$lf"))"; }
}

# Key of the PCA caches: the reference files and every PCA setting.
pca_key() {  # pca_key BUILD
  printf '%s\n' pca-v2 "$(build_var REFPOP "$1")" "$(build_var REFPOP_KING "$1")" "$(build_var HIGH_LD "$1")" \
    "$PCA_GENO" "$PCA_MIND" "$PCA_MAF" "$PCA_HWE" "$PCA_INDEP_PAIRWISE" "$PCA_N" | md5sum | cut -c1-12
}
PCA_KEEP="pca.eigenvec pca.eigenval pca.eigenvec.allele pca.acount pca_prune.prune.in pca_sites.tsv pca_sites.positions proj_ref.sscore"

# pca_reference BUILD DIR TARGET [plink2 options limiting the variants]: PCA on the
# unrelated reference people (pgsc_calc settings) and the reference people's PCs.
# TARGET: the person's variants (a .pvar with .afreq.gz/.vmiss.gz of the same name,
# no dots in the name), or "all" (0/0 fill: the filled person has every reference
# PCA variant, so the reference PCA variants are matched to themselves)
pca_reference() {
  local b=$1 d=$2 tgt=$3; shift 3
  local refpop king highld pc_last=$((5 + PCA_N))
  refpop=$(build_var REFPOP "$b"); king=$(build_var REFPOP_KING "$b"); highld=$(build_var HIGH_LD "$b")
  plink_log "$d/pca_ref.stdout" --pfile "$refpop" vzs --remove "$king" "$@" \
    "${PCA_IDS[@]}" --snps-only just-acgt --rm-dup exclude-all \
    --geno "$PCA_GENO" --mind "$PCA_MIND" --maf "$PCA_MAF" --hwe "$PCA_HWE" --autosome \
    --make-pgen --out "$d/pca_ref"
  # PCA variants (user decision, audit row 4): pgscatalog-intersect's PCA_ELIGIBLE
  # (pgsc_calc INTERSECT_VARIANTS, maf_target 0, geno_miss 0.1): not strand-ambiguous,
  # not multiallelic in the reference or the person. Its CHR:POS:A0:A1 (alleles in
  # alphabetical order) is the PCA variant ID (PCA_IDS). Its file has Windows line ends (\r).
  if [[ $tgt == all ]]; then
    plink_log "$d/pca_self.stdout" --pfile "$d/pca_ref" --freq --missing vcols=fmissdosage,fmiss \
      --make-just-pvar --out "$d/pca_self"
    gzip -f "$d/pca_self.afreq" "$d/pca_self.vmiss"; tgt="$d/pca_self.pvar"
  fi
  mkdir -p "$d/intersect"
  "$PGSC_BIN/pgscatalog-intersect" --ref "$d/pca_ref.pvar" --target "$tgt" --chrom ALL \
    --maf_target 0 --geno_miss "$PCA_GENO" --outdir "$d/intersect" > "$d/intersect.stdout" 2>&1 \
    || { tail -20 "$d/intersect.stdout" >&2; die "pgscatalog-intersect failed"; }
  zcat "$d/intersect/matched_variants.txt.gz" \
    | awk -F'\t' '{sub(/\r$/, "")} NR == 1 {for (i = 1; i <= NF; i++) h[$i] = i; next} $h["PCA_ELIGIBLE"] == "True" {print $h["CHR:POS:A0:A1"]}' \
    > "$d/pca_candidates.ids"
  rm -rf "$d/intersect" "$d"/pca_self.*
  plink_log "$d/pca_prune.stdout" --pfile "$d/pca_ref" --extract "$d/pca_candidates.ids" \
    --indep-pairwise $PCA_INDEP_PAIRWISE --exclude range "$highld" --out "$d/pca_prune"
  plink_log "$d/pca.stdout" --pfile "$d/pca_ref" --extract "$d/pca_prune.prune.in" \
    --freq counts --pca allele-wts "$PCA_N" vcols=chrom,ref,alt --out "$d/pca"
  python3 "$PIPELINE_DIR/prs_helpers.py" pca_sites "$d"
  # projection (plink2's documented method): .eigenvec.allele columns 2 = ID, 5 = A1, 6.. = PCs
  plink_log "$d/proj_ref.stdout" --pfile "$refpop" vzs --extract range "$d/pca_sites.positions" --snps-only just-acgt \
    "${PCA_IDS[@]}" --read-freq "$d/pca.acount" \
    --score "$d/pca.eigenvec.allele" 2 5 header-read no-mean-imputation variance-standardize \
    --score-col-nums 6-$pc_last --out "$d/proj_ref"
}

# finish_cache TMPDIR DIR FILES...: keep FILES only, mark done, move into place
finish_cache() {
  local t=$1 d=$2; shift 2
  local f; for f in "$t"/*; do [[ " $* " == *" $(basename "$f") "* ]] || rm -f "$f"; done
  touch "$t/done"
  mv -T "$t" "$d" 2>/dev/null || rm -rf "$t"     # another run finished it first: keep that one
}

# pca_ref_cache BUILD: the reference part of the PCA over all reference PCA
# variants (used with the 0/0 fill, and as the PCA sites called from BAM/CRAM),
# made once per build in reference/pca/cache/; prints its folder
pca_ref_cache() {
  local b=$1 c t
  c="$REF_DIR/pca/cache/${b}_$(pca_key "$b")"
  lock "$c.lock" "the PCA reference part for $b"   # made by one run; the others wait for it
  if [[ ! -e "$c/done" ]]; then
    log "PCA reference part for $b: making it (once; kept in $c)"
    mkdir -p "$REF_DIR/pca/cache"; t=$(mktemp -d "$REF_DIR/pca/cache/tmp.XXXXXX")
    pca_reference "$b" "$t" all
    finish_cache "$t" "$c" $PCA_KEEP
  else
    log "PCA reference part for $b: reused ($c)"
  fi
  unlock "$c.lock"
  echo "$c"
}
