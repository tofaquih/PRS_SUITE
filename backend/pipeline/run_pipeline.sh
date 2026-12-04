#!/usr/bin/env bash
# Run the genetic file handling for one input of one case.
#
# Usage:
#   PRS_ID=PGS003866 bash run_pipeline.sh CASE LABEL FILE [FILE ...]
#   (in Docker: docker run -e PRS_ID=PGS003866 ...)
#
#   PRS_ID which PRS (required): the weight files are the files in WEIGHTS_DIR
#          (reference/prs_weights/) whose name contains PRS_ID; the build of each
#          is read from its name (GRCh37 / GRCh38). Column settings: config.sh.
#   CASE   the person/case, e.g. case001
#   LABEL  a short name you choose for this input, e.g. bed or vcf1
#          (letters, digits, _ . - only); several inputs of one case never
#          overwrite each other as long as their labels differ
#   FILE can be: FASTQ (R1 [R2]), BAM/CRAM, VCF/VCF.GZ/BCF (one or several,
#   e.g. per chromosome; a gVCF too), or a PLINK set (give the .bed; .bim/.fam must sit next to it).
#   The input must contain exactly ONE person.
#
# Each input is processed on its own genome build (GRCh37 or GRCh38) with that
# build's genome, weights, imputation panel and genetic map. Nothing about the
# person's genotypes is lifted between builds. If the weight file for the
# data's build is missing, the other build's weights are lifted instead.
#
# Cleaning (Round 48) is done once per input and reused by every PRS:
#   VCF / PLINK input: data/work/CASE/inputs/LABEL/clean/
#   BAM / FASTQ / gVCF input: data/work/CASE/inputs/LABEL/clean_PRS_ID/ (genotypes
#     are taken at the PRS's score sites from the whole-genome gVCF, Round 66); shared
#     by every PRS: the gVCF, data/work/CASE/inputs/LABEL/gvcf/person.g.vcf.gz (made
#     from the reads once, or the uploaded gVCF), and a FASTQ's alignment,
#     data/work/CASE/inputs/LABEL/aligned.bam
#   It holds input.vcf.gz (the input before cleaning), genotypes.pre_imputation.vcf.gz
#   (cleaned), qc.json and clean_done.json (the files and build it was made from).
#   If it exists for the same files and build, cleaning is skipped; for other
#   files the run stops (delete that folder, or run_case_v2.sh --redo).
# Results (only what you read): data/results/CASE/PRS_ID/LABEL/
#   input_info.json              format + genome build + how it was decided
#   qc.json                      call rate, heterozygosity
#   coverage_report.json         score variants at every stage
#   prs_info.json                the weight file used
# PRS-specific files (weights, imputation if IMPUTE=yes, per-variant tables):
#   data/work/CASE/PRS_ID/LABEL/
# Log: logs/CASE.PRS_ID.LABEL.log
source "$(dirname "$0")/lib.sh"

[[ $# -ge 3 ]] || die "usage: run_pipeline.sh CASE LABEL FILE [FILE ...]"
job=$1; name=$2; shift 2
[[ $name =~ ^[A-Za-z0-9_.-]+$ ]] || die "LABEL '$name': use letters, digits, _ . - only"
[[ -n $PRS_ID ]] || die "PRS_ID is not set: which PRS? e.g. docker run -e PRS_ID=PGS003866 ..."
[[ $PRS_ID =~ ^[A-Za-z0-9_.-]+$ ]] || die "PRS_ID '$PRS_ID': use letters, digits, _ . - only"
work="$WORK_ROOT/$job/$PRS_ID/$name"; res="$work/out"; final="$RESULTS_ROOT/$job/$PRS_ID/$name"
mkdir -p "$work" "$res" "$final" "$APP_DIR/logs"
exec 2> >(tee -a "$APP_DIR/logs/$job.$PRS_ID.$name.log" >&2)
# input file names are not printed (user, Round 63): only how many and the label
log "case $job, PRS $PRS_ID, label $name: $# input file(s)"
n_steps=7
# the weight files of this PRS, found by name
python3 "$PIPELINE_DIR/find_weight_files.py" "$WEIGHTS_DIR" "$PRS_ID" "$res/weight_files.json"
P="$PIPELINE_DIR"

# 1. what was uploaded (worked out once per input: kept in data/work/CASE/inputs/LABEL/)
step 1 $n_steps "file type and genome build"
inputs="$WORK_ROOT/$job/inputs/$name"; mkdir -p "$inputs"
ikey=$(python3 -c "import json,sys; print(json.dumps(sys.argv[1:]))" "$@" "INPUT_BUILD=${INPUT_BUILD:-}" "FASTQ_ALIGN_BUILD=${FASTQ_ALIGN_BUILD:-}")
if [[ -s "$inputs/input_info.json" && -s "$inputs/input_info.key" && $(cat "$inputs/input_info.key") == "$ikey" ]]; then
  log "input type and build already worked out for these files: reused"
else
  rm -f "$inputs/input_info.key"
  python3 "$P/01_identify_input_format_and_genome_build.py" \
    "$inputs/input_info.json" "$FASTA_GRCh37" "$FASTA_GRCh38" "$@" > /dev/null
  echo "$ikey" > "$inputs/input_info.key"
fi
cp "$inputs/input_info.json" "$res/input_info.json"
read -r fmt build < <(python3 -c "import json;d=json.load(open('$res/input_info.json'));print(d['format'], d['build'])")
mapfile -t files < <(python3 -c "import json;print('\n'.join(json.load(open('$res/input_info.json'))['files']))")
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

# 2. weights for this build (lift the other build's weights only if needed)
step 2 $n_steps "weight file for $build (pgscatalog-format; reference panel for rows without an other allele)"
wfile() { python3 -c "import json;print(json.load(open('$res/weight_files.json'))['$1'] or '')"; }
weights=$(wfile "$build")
if [[ -z $weights ]]; then
  other=GRCh37; [[ $build == GRCh37 ]] && other=GRCh38
  src=$(wfile "$other")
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

# 3.-5. cleaning, once per input (see the top)
clean="$inputs/clean"; [[ $fmt == fastq || $fmt == bam || $fmt == gvcf ]] && clean="$inputs/clean_$PRS_ID"
# the key holds DROP_AMBIGUOUS too (Round 57): a cleaning made with the other setting is not reused;
# for BAM/FASTQ/gVCF also the score sites (Round 62): other sites -> genotypes are not reused
sites_md5=""; [[ $fmt == fastq || $fmt == bam || $fmt == gvcf ]] && sites_md5=$(zcat "$work/score_sites.$build.tsv.gz" | md5sum | cut -c1-32)
key=$(python3 -c "import json,sys; d={'files': sys.argv[4:], 'build': sys.argv[1], 'DROP_AMBIGUOUS': sys.argv[2]}
if sys.argv[3]: d['score_sites_md5'] = sys.argv[3]
print(json.dumps(d))" "$build" "$DROP_AMBIGUOUS" "$sites_md5" "${files[@]}")
if [[ -s "$clean/clean_done.json" ]]; then
  [[ $(cat "$clean/clean_done.json") == "$key" ]] \
    || die "$clean holds the cleaning of other files, another build or another DROP_AMBIGUOUS ($(cat "$clean/clean_done.json")); delete that folder (run_case_v2.sh --redo) to replace it"
  step 5 $n_steps "genotypes, cleaning and QC: already done for this file, reused"
else
  rm -rf "$clean"; mkdir -p "$clean"
  if [[ $fmt == fastq || $fmt == bam || $fmt == gvcf ]]; then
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
    fastq) step 3 $n_steps "genotypes from the reads: alignment (bwa) and calling (bcftools)" ;;
    bam)   step 3 $n_steps "genotypes from the reads (BAM/CRAM; whole-genome gVCF once, bcftools)" ;;
    gvcf)  step 3 $n_steps "genotypes at the score and PCA sites from the gVCF (bcftools)" ;;
    *)     step 3 $n_steps "one VCF from the input ($fmt)" ;;
  esac
  case $fmt in
    fastq)
      sample=person   # read group / sample name (not the file name, Round 63)
      # the alignment depends only on the files and the build (shared by every PRS)
      akey=$(python3 -c "import json,sys; print(json.dumps({'files': sys.argv[2:], 'build': sys.argv[1]}))" "$build" "${files[@]}")
      if [[ ! -s "$inputs/aligned.bam.done" || $(cat "$inputs/aligned.bam.done") != "$akey" ]]; then
        rm -rf "$inputs/gvcf"   # a new alignment: its gVCF is made again
        bash "$P/02_align_fastq.sh" "$inputs/aligned.bam" "$sample" "$fasta" "${files[@]}"
        echo "$akey" > "$inputs/aligned.bam.done"
      else
        log "alignment already done for these files: reused ($inputs/aligned.bam)"
      fi
      bash "$P/03_call_genotypes_from_bam.sh" "$clean/input.vcf.gz" "$fasta" \
        "$clean/call_sites.tsv.gz" "$inputs/gvcf" "$inputs/aligned.bam" ;;
    bam)
      bash "$P/03_call_genotypes_from_bam.sh" "$clean/input.vcf.gz" "$fasta" \
        "$clean/call_sites.tsv.gz" "$inputs/gvcf" "${files[@]}" ;;
    gvcf)
      # the uploaded gVCF(s) as one indexed file, once per input (key: the files)
      gkey=$(python3 -c "import json,sys; print(json.dumps({'files': sys.argv[1:]}))" "${files[@]}")
      if [[ -s "$inputs/gvcf/done.json" && $(cat "$inputs/gvcf/done.json") == "$gkey" ]]; then
        log "gVCF: already joined for these files, reused"
      else
        rm -rf "$inputs/gvcf"; mkdir -p "$inputs/gvcf"
        bash "$P/05_merge_vcfs.sh" "$inputs/gvcf/person.g.vcf.gz" "${files[@]}"
        echo "$gkey" > "$inputs/gvcf/done.json"
      fi
      log "genotypes at $(zcat "$clean/call_sites.tsv.gz" | wc -l) sites from the gVCF (bcftools merge --gvcf)"
      gvcf_at_sites "$inputs/gvcf/person.g.vcf.gz" "$fasta" "$clean/call_sites.tsv.gz" "$clean/input.vcf.gz" ;;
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

  # 4. harmonize to this build's genome
  step 4 $n_steps "cleaning: chromosomes, multiallelic split, REF/strand, indels (bcftools)"
  hmode=array; [[ $fmt == fastq || $fmt == bam || $fmt == gvcf ]] && hmode=sequencing
  bash "$P/07_harmonize_to_reference.sh" "$clean/genotypes.pre_imputation.vcf.gz" "$clean/input.vcf.gz" "$hmode" "$fasta"

  # 5. sample QC (report only)
  step 5 $n_steps "sample QC: call rate, heterozygosity (plink2)"
  python3 "$P/08_sample_qc.py" "$clean/qc.json" "$clean/genotypes.pre_imputation.vcf.gz" "$QC_MAX_MISSING"
  echo "$key" > "$clean/clean_done.json"      # written last: marks the cleaning as complete
fi
pre="$clean/genotypes.pre_imputation.vcf.gz"
echo "$clean" > "$res/clean_dir"
cp "$clean/qc.json" "$res/"

# 6. imputation + DR2, with this build's panel
step 6 $n_steps "imputation (IMPUTE=$IMPUTE)"
do_impute=$IMPUTE
[[ $do_impute == auto ]] && { [[ $fmt == vcf || $fmt == plink ]] && do_impute=yes || do_impute=no; }
stages=("pre_imputation=$pre")
if [[ $do_impute == yes ]]; then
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
#    files: those stay in the work folders)
for f in input_info.json qc.json coverage_report.json prs_info.json; do
  if [[ -e "$res/$f" ]]; then cp "$res/$f" "$final/"; fi
done
log "case $job, PRS $PRS_ID, label $name done ($build): results in $final"
