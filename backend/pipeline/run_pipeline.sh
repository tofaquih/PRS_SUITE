#!/usr/bin/env bash
# Run the genetic file handling for one input of one case.
#
# Usage:
#   PRS_ID=PGS003866 bash run_pipeline.sh CASE LABEL FILE [FILE ...]
#   (in Docker: docker run -e PRS_ID=PGS003866 ...)
#
#   PRS_ID which PRS (required): the weight files are the files in WEIGHTS_DIR
#          (reference/prs_weights/) whose name contains PRS_ID as a whole word
#          (PGS00386 does not take PGS003866); the build of each is read from its
#          name (GRCh37 / GRCh38). Column settings: config.sh.
#   CASE   the person/case, e.g. case001 (letters, digits, _ . - only)
#   LABEL  a short name you choose for this input, e.g. bed or vcf1
#          (letters, digits, _ . - only). A label holds ONE input: a label already
#          used for other files of the case stops the run (Round 71), so results of
#          one input never replace another's.
#   FILE can be: FASTQ (R1 [R2]; several lanes: every R1 and R2, paired by name),
#   BAM/CRAM, VCF/VCF.GZ/BCF (one or several, e.g. per chromosome; a gVCF too), or a
#   PLINK set (give the .bed; .bim/.fam must sit next to it).
#   The input must contain exactly ONE person.
#
# Each input is processed on its own genome build (GRCh37 or GRCh38) with that
# build's genome, weights, imputation panel and genetic map. Nothing about the
# person's genotypes is lifted between builds. If the weight file for the
# data's build is missing, the other build's weights are lifted instead.
#
# Made once and reused (Rounds 48, 66, 71), in data/work/CASE/inputs/LABEL/, each in a
# folder named by a key of everything it depends on (the files' names, sizes and
# times, and the settings), so other files or settings get their own folder and runs
# can go at the same time (each folder is built under a lock, by one run only):
#   info_KEY/    input_info.json: format + genome build
#   align_KEY/   FASTQ: the alignment (aligned.bam) and its flagstat
#   gvcf_KEY/    BAM/CRAM/FASTQ: the whole-genome gVCF from the reads and read QC;
#                gVCF input: the uploaded gVCF(s) joined
#   clean_KEY/   input.vcf.gz (the input before cleaning; for reads/gVCF the genotypes
#                at the score and PCA sites), genotypes.pre_imputation.vcf.gz (cleaned),
#                qc.json, clean_done.json (its key, written last)
#   Old folders are not deleted (run_case_v2.sh --redo deletes the label's folder).
# Results (only what you read): data/results/CASE/PRS_ID/LABEL/
#   input_info.json              format + genome build + how it was decided
#   qc.json                      sample QC with its flags
#   coverage_report.json         score variants at every stage
#   prs_info.json                the weight file used
# PRS-specific files (weights, imputation if IMPUTE=yes, per-variant tables):
#   data/work/CASE/PRS_ID/LABEL/
# Log: logs/CASE.PRS_ID.LABEL.log
source "$(dirname "$0")/lib.sh"

[[ $# -ge 3 ]] || die "usage: run_pipeline.sh CASE LABEL FILE [FILE ...]"
job=$1; name=$2; shift 2
valid_name "$job" CASE
valid_name "$name" LABEL
[[ -n $PRS_ID ]] || die "PRS_ID is not set: which PRS? e.g. docker run -e PRS_ID=PGS003866 ..."
valid_name "$PRS_ID" PRS_ID
work="$WORK_ROOT/$job/$PRS_ID/$name"; res="$work/out"; final="$RESULTS_ROOT/$job/$PRS_ID/$name"
mkdir -p "$work" "$res" "$final" "$APP_DIR/logs"
exec 2> >(tee -a "$APP_DIR/logs/$job.$PRS_ID.$name.log" >&2)
# input file names are not printed (user, Round 63): only how many and the label
log "case $job, PRS $PRS_ID, label $name: $# input file(s)"
# one run of this case, PRS and label at a time (12_score_prs.sh takes the same lock)
lock "$WORK_ROOT/$job/$PRS_ID/$name.lock" "case $job, PRS $PRS_ID, label $name"
for f in "$@"; do [[ -e $f || -e $f.bed ]] || die "input file $f not found"; done
n_steps=7
# the weight files of this PRS, found by name
python3 "$PIPELINE_DIR/find_weight_files.py" "$WEIGHTS_DIR" "$PRS_ID" "$res/weight_files.json"
P="$PIPELINE_DIR"

# 1. what was uploaded (worked out once per input and settings)
step 1 $n_steps "file type and genome build"
inputs="$WORK_ROOT/$job/inputs/$name"; mkdir -p "$inputs"
lock "$inputs/.lock" "input $name of case $job"
# the label holds one input (Round 71): another input under it would replace its results
files_json=$(python3 -c 'import json, sys; print(json.dumps(sys.argv[1:]))' "$@")
if [[ -s "$inputs/label_files.json" ]]; then
  [[ $(cat "$inputs/label_files.json") == "$files_json" ]] \
    || die "label '$name' of case $job is already used for other input files; give this input another label (or delete the old one: run_case_v2.sh --redo)"
else
  echo "$files_json" > "$inputs/label_files.json"
fi
ikey=$(cache_key INPUT_BUILD="${INPUT_BUILD:-}" FASTQ_ALIGN_BUILD="${FASTQ_ALIGN_BUILD:-}" -- "$@")
idir="$inputs/info_$(key_hash "$ikey")"
if [[ -s "$idir/done" && $(cat "$idir/done") == "$ikey" ]]; then
  log "input type and build already worked out for these files: reused"
else
  rm -rf "$idir"; mkdir -p "$idir"
  python3 "$P/01_identify_input_format_and_genome_build.py" \
    "$idir/input_info.json" "$FASTA_GRCh37" "$FASTA_GRCh38" "$@" > /dev/null
  echo "$ikey" > "$idir/done"
fi
unlock "$inputs/.lock"
cp "$idir/input_info.json" "$res/input_info.json"
fmt=$(json_get "$res/input_info.json" format); build=$(json_get "$res/input_info.json" build)
mapfile -t files < <(json_get "$res/input_info.json" files)
# a gVCF (0/0 reference blocks) is read at the sites, like the reads (Round 66)
if [[ $fmt == vcf ]]; then
  ng=0; for f in "${files[@]}"; do if is_gvcf "$f"; then ng=$((ng + 1)); fi; done
  (( ng == 0 || ng == ${#files[@]} )) || die "$ng of the ${#files[@]} input files are gVCFs: upload gVCFs or VCFs, not both"
  (( ng == 0 )) || fmt=gvcf
fi
log "input: $fmt, build: $build"

if [[ $fmt == fastq ]]; then
  [[ -n $FASTQ_ALIGN_BUILD ]] || die "FASTQ_ALIGN_BUILD is not set (GRCh37 or GRCh38): see config.sh"
  build=$FASTQ_ALIGN_BUILD
fi
[[ $build == GRCh37 || $build == GRCh38 ]] || die "build '$build' is not supported"
fasta=$(build_var FASTA "$build")
need_file "$fasta.fai" "$build genome FASTA + .fai"
reads=no; [[ $fmt == fastq || $fmt == bam || $fmt == gvcf ]] && reads=yes

# 2. weights for this build (lift the other build's weights only if needed)
step 2 $n_steps "weight file for $build (pgscatalog-format; reference panel for rows without an other allele)"
weights=$(json_get "$res/weight_files.json" "$build")
if [[ -z $weights ]]; then
  other=GRCh37; [[ $build == GRCh37 ]] && other=GRCh38
  src=$(json_get "$res/weight_files.json" "$other")
  [[ -n $src ]] || die "no weight file for $PRS_ID"
  chain=$(build_var CHAIN "${other}_to_${build}")
  need_file "$chain" "chain file $other -> $build"
  log "no $build weight file: lifting $other weights"
  weights="$work/weights.lifted_to_$build.txt.gz"
  python3 "$P/lift_weight_positions.py" "$src" "$chain" "$build" "$weights"
  cp "$weights.lift_counts.tsv" "$res/weights_lift_counts.tsv"
fi
refpop_b=$(build_var REFPOP "$build"); need_file "$refpop_b.pvar.zst" "reference panel ($build)"
python3 "$P/prepare_score_sites.py" "$weights" "$fasta" "$build" "$work" "$CHROMS" "$refpop_b"
cp "$work/score_variants.$build.tsv" "$work/prs_info.json" "$work/scorefile_match.$build.txt.gz" "$res/"

# 3a. reads and gVCF input: the folder of the whole-genome gVCF (shared by every PRS)
gdir=""; read_qc=(); bam_files=()
if [[ $fmt == fastq ]]; then
  # the alignment depends only on the files and the build (shared by every PRS)
  akey=$(cache_key build="$build" fasta="$fasta" -- "${files[@]}")
  adir="$inputs/align_$(key_hash "$akey")"
  lock "$adir.lock" "the alignment of input $name"
  if [[ -s "$adir/done" && $(cat "$adir/done") == "$akey" ]]; then
    log "alignment already done for these files: reused"
  else
    rm -rf "$adir"; mkdir -p "$adir"
    step 3 $n_steps "alignment of the reads (bwa mem, samtools)"
    bash "$P/02_align_fastq.sh" "$adir/aligned.bam" person "$fasta" "${files[@]}"
    echo "$akey" > "$adir/done"
  fi
  unlock "$adir.lock"
  bam_files=("$adir/aligned.bam"); read_qc+=("$adir/aligned.flagstat.json")
elif [[ $fmt == bam ]]; then
  bam_files=("${files[@]}")
fi
if (( ${#bam_files[@]} )); then
  # calling settings are in the key: other settings, another gVCF
  gkey=$(cache_key fasta="$fasta" CHROMS="$CHROMS" MIN_DP="$MIN_DP" CALL_MIN_MAPQ="$CALL_MIN_MAPQ" \
         CALL_MIN_BASEQ="$CALL_MIN_BASEQ" -- "${bam_files[@]}")
  gdir="$inputs/gvcf_$(key_hash "$gkey")"
  read_qc+=("$gdir/read_qc.json")
elif [[ $fmt == gvcf ]]; then
  gkey=$(cache_key -- "${files[@]}")
  gdir="$inputs/gvcf_$(key_hash "$gkey")"
  lock "$gdir.lock" "the gVCF of input $name"
  if [[ -s "$gdir/done.json" && $(cat "$gdir/done.json") == "$gkey" ]]; then
    log "gVCF: already joined for these files, reused"
  else
    rm -rf "$gdir"; mkdir -p "$gdir"
    bash "$P/05_merge_vcfs.sh" "$gdir/person.g.vcf.gz" "${files[@]}"
    echo "$gkey" > "$gdir/done.json"
  fi
  unlock "$gdir.lock"
fi

# 3.-5. cleaning, once per input, build and settings (see the top). The key holds
# DROP_AMBIGUOUS (Round 57), the genotype-quality settings (Round 71), and for
# reads/gVCF the score sites (Round 62) and the gVCF.
sites_md5=""; [[ $reads == yes ]] && sites_md5=$(zcat "$work/score_sites.$build.tsv.gz" | md5sum | cut -c1-32)
# clean_version: raised when the cleaning code changes what it writes (72: indels no
# longer left-aligned), so an older cleaning is not reused
key=$(cache_key clean_version=72 format="$fmt" build="$build" DROP_AMBIGUOUS="$DROP_AMBIGUOUS" VCF_REQUIRE_PASS="$VCF_REQUIRE_PASS" \
      MIN_DP="$MIN_DP" MIN_GQ="$MIN_GQ" score_sites_md5="$sites_md5" gvcf="$(basename "${gdir:-none}")" \
      CHROMS="$CHROMS" -- "${files[@]}")
clean="$inputs/clean_$(key_hash "$key")"
lock "$clean.lock" "the cleaning of input $name"
if [[ -s "$clean/clean_done.json" && $(cat "$clean/clean_done.json") == "$key" ]]; then
  step 5 $n_steps "genotypes, cleaning and QC: already done for this file and these settings, reused"
else
  rm -rf "$clean"; mkdir -p "$clean"
  if [[ $reads == yes ]]; then
    # sites to take from the gVCF: the score sites, plus the build's PCA reference
    # sites so the PCA has enough variants whatever the PRS (a PCA site at a score
    # position is left out: the score site is called there)
    refc=$(pca_ref_cache "$build"); p=$(chr_prefix "$fasta")
    { zcat "$work/score_sites.$build.tsv.gz"
      awk -v p="$p" 'BEGIN {FS = OFS = "\t"} {c = $1; sub(/^chr/, "", c); print p c, $2, $3 "," $4}' "$refc/pca_sites.tsv"
    } | awk -F'\t' '!seen[$1 FS $2]++' | sort -k1,1V -k2,2n | bgzip > "$clean/call_sites.tsv.gz"
    tabix -f -s1 -b2 -e2 "$clean/call_sites.tsv.gz"
  fi
  # 3. get to one VCF on this build
  case $fmt in
    fastq|bam) step 3 $n_steps "genotypes from the reads (whole-genome gVCF once, bcftools)" ;;
    gvcf)      step 3 $n_steps "genotypes at the score and PCA sites from the gVCF (bcftools)" ;;
    *)         step 3 $n_steps "one VCF from the input ($fmt)" ;;
  esac
  case $fmt in
    fastq|bam)
      bash "$P/03_call_genotypes_from_bam.sh" "$clean/input.vcf.gz" "$fasta" \
        "$clean/call_sites.tsv.gz" "$gdir" "${bam_files[@]}" ;;
    gvcf)
      log "genotypes at $(zcat "$clean/call_sites.tsv.gz" | wc -l) sites from the gVCF (bcftools merge --gvcf)"
      gvcf_at_sites "$gdir/person.g.vcf.gz" "$fasta" "$clean/call_sites.tsv.gz" "$clean/input.vcf.gz" ;;
    vcf)
      bash "$P/05_merge_vcfs.sh" "$clean/input.vcf.gz" "${files[@]}" ;;
    plink)
      vcfs=()
      n=0
      for p in "${files[@]}"; do   # converted files named plink_N (no input names, Round 63)
        n=$((n + 1))
        bash "$P/04_convert_plink_to_vcf.sh" "$clean/plink_$n.vcf.gz" "$p"
        vcfs+=("$clean/plink_$n.vcf.gz")
      done
      bash "$P/05_merge_vcfs.sh" "$clean/input.vcf.gz" "${vcfs[@]}" ;;
  esac

  # exactly one person
  n_people=$(bcftools query -l "$clean/input.vcf.gz" | wc -l)
  [[ $n_people == 1 ]] || die "the input has $n_people people; upload one person per run"

  # 4. FILTER and genotype quality, then harmonize to this build's genome
  step 4 $n_steps "cleaning: FILTER, genotype DP/GQ, chromosomes, multiallelic split, REF/strand, indels (bcftools)"
  hmode=array; [[ $reads == yes ]] && hmode=sequencing
  bash "$P/07_harmonize_to_reference.sh" "$clean/genotypes.pre_imputation.vcf.gz" "$clean/input.vcf.gz" "$hmode" "$fasta"

  # 5. sample QC (flags; QC_ACTION=stop makes a flag stop the run)
  step 5 $n_steps "sample QC: call rate, heterozygosity, allele balance, sex, reads"
  # sex from chromosome X: the input (VCF/PLINK), the joined gVCF, or the reads' X depth
  qc_args=(); case $fmt in vcf|plink) qc_args=(--sex-vcf "$clean/input.vcf.gz") ;; gvcf) qc_args=(--sex-vcf "$gdir/person.g.vcf.gz") ;; esac
  (( ${#read_qc[@]} )) && qc_args+=(--read-qc "${read_qc[@]}")
  python3 "$P/08_sample_qc.py" --out "$clean/qc.json" --vcf "$clean/genotypes.pre_imputation.vcf.gz" \
    --format "$fmt" --build "$build" --counts "$clean/genotypes.pre_imputation.harmonize_counts.tsv" "${qc_args[@]}"
  echo "$key" > "$clean/clean_done.json"      # written last: marks the cleaning as complete
fi
unlock "$clean.lock"
pre="$clean/genotypes.pre_imputation.vcf.gz"
echo "$clean" > "$res/clean_dir"
cp "$clean/qc.json" "$res/"
if [[ $QC_ACTION == stop ]] && [[ -n $(json_get "$res/qc.json" flags) ]]; then
  cp "$res/qc.json" "$final/"
  die "sample QC flags (QC_ACTION=stop): $(json_get "$res/qc.json" flags | tr '\n' ';')"
fi

# 6. imputation + DR2, with this build's panel
step 6 $n_steps "imputation (IMPUTE=$IMPUTE)"
do_impute=$IMPUTE
[[ $do_impute == auto ]] && { [[ $fmt == vcf || $fmt == plink ]] && do_impute=yes || do_impute=no; }
stages=("pre_imputation=$pre")
if [[ $do_impute == yes ]]; then
  # a variants-only file (one person, no 0/0) has no 0/0 sites: Beagle would take every
  # 0/0 site for untyped and impute it (audit A9, Round 71)
  homref=$(set +o pipefail; bcftools view -H -i 'GT="RR"' "$pre" | head -1 | wc -l)
  [[ $(bcftools query -l "$pre" | wc -l) != 1 || $homref == 1 ]] \
    || die "IMPUTE=yes on a variants-only file (no 0/0 genotype): Beagle would impute over the person's 0/0 sites; use IMPUTE=no (the 0/0 fill is in 12_score_prs.sh)"
  bash "$P/09_impute_beagle.sh" "$res/genotypes.imputed.vcf.gz" "$pre" "$work/score_sites.$build.txt" "$build"
  stages+=("post_imputation=$res/genotypes.imputed.vcf.gz")
  for t in $DR2_THRESHOLDS; do
    bash "$P/10_filter_dr2.sh" "$res/genotypes.dr2_$t.vcf.gz" "$res/genotypes.imputed.vcf.gz" "$t"
    stages+=("post_dr2_$t=$res/genotypes.dr2_$t.vcf.gz")
  done
else
  log "imputation skipped (IMPUTE=$IMPUTE, input $fmt)"
fi

# 7. coverage of the score variants at every stage
step 7 $n_steps "coverage of the score variants"
python3 "$P/11_score_variant_coverage_report.py" "$res/coverage_report" \
  "$work/score_variants.$build.tsv" "${stages[@]}"

# 8. copy the results you read to data/results/CASE/PRS_ID/LABEL/ (no genotype
#    files: those stay in the work folders); reads: the covered regions (Round 76)
if (( ${#bam_files[@]} )) && [[ -s "$gdir/covered_regions.bed.gz" ]]; then
  cp "$gdir/covered_regions.bed.gz" "$final/"
fi
for f in input_info.json qc.json coverage_report.json prs_info.json; do
  if [[ -e "$res/$f" ]]; then cp "$res/$f" "$final/"; fi
done
log "case $job, PRS $PRS_ID, label $name done ($build): results in $final"
