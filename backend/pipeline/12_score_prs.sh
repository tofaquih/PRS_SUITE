#!/usr/bin/env bash
# PRS for one input that run_pipeline.sh has finished: raw score, PC adjustment,
# percentile and risk band, against two reference sets (all people, and MID),
# with both plink2 and PRSice-2.
#
# Usage: PRS_ID=PGS003866 bash 12_score_prs.sh CASE LABEL [GENOTYPES_VCF]
#   (in Docker: docker run -e PRS_ID=PGS003866 ...)
#   PRS_ID, CASE, LABEL  the same as given to run_pipeline.sh
#   GENOTYPES_VCF  genotypes to score; default: the cleaned genotypes
#   (data/work/CASE/inputs/LABEL/clean*/genotypes.pre_imputation.vcf.gz).
#   The PCA always uses the cleaned genotypes (the person's own variants).
#
# Settled with the user (LOG Rounds 40-42):
#   - weights as published (no clumping, no p-value thresholds); score = average
#   - reference sets: ALL people and SuperPop == MID; relatives kept in both
#   - person and reference scored on the SAME variants: score variants the
#     person's file has that are also in the reference; matched by pgscatalog-match;
#     a missing genotype is scored with the reference set's allele frequency, as
#     pgsc_calc does (Round 61; was left out since Round 42)
#   - A/T and C/G score variants kept (pgscatalog-match --keep_ambiguous, user Round 56)
#   - allele frequencies for missing genotypes (reference people and the person) from each set itself
#   - both tools score the person and the reference; each tool's person score
#     is compared with its own reference scores
#   - PCA: unrelated reference people only, pgsc_calc settings, 10 PCs;
#     person and reference people placed on the PCs by plink2 projection
#   - methods (METHODS, Round 74): PC adjustment fitted on ALL (10 PCs, PCS_PER_SET), or
#     none, ranked among ALL (Global) or the Middle East people (MiddleEast)
#   - percentile by z-score (normal curve) and by rank; a band for each
#   - variants-only input (one person, no 0/0 anywhere, e.g. a WGS variant file):
#     score and PCA sites missing from the file are filled as 0/0, genome-wide,
#     but only where the ORIGINAL input has no record (Round 42).
#     FILL_HOM_REF: auto (fill when the file has no 0/0 at all), yes (always fill:
#     a variants-only file with a few 0/0 records), no (never fill: the file is
#     scored as it is; plink2 reads a 0/0-free file with --vcf-allow-no-nonvar).
#
# Made once and reused (Round 48):
#   - the person's cleaned genotypes as a plink2 file set (person_all), and
#     whether the file is variants-only: in the input's clean folder
#   - PCA with fill: the reference part (filter, LD prune, PCA, reference
#     people's PCs) once per build in reference/pca/cache/; the person's PCs once
#     per input (clean folder)
#   - PCA without fill (depends on the person's variants): once per input
#   A cache is used only if it was made with the same reference files and PCA
#   settings (pca_key below); otherwise it is made again.
#
# Results: data/results/CASE/PRS_ID/LABEL/<run>/, where <run> is
#   prs         nothing filled, file has 0/0 records (normal input)
#   prs_fill    0/0 filled
#   prs_nofill  nothing filled, file has no 0/0 at all (FILL_HOM_REF=no)
#   with RUN_TAG=X set: <run>_X instead (e.g. prs_fill_X), so earlier results stay
#   with prs_result.json (the summary), reference_scores.tsv, score_file.tsv.
# Intermediate files: data/work/CASE/PRS_ID/LABEL/<run>/ (run_case_v2.sh deletes
# them after a successful run)
source "$(dirname "$0")/lib.sh"

[[ $# -ge 2 ]] || die "usage: PRS_ID=... 12_score_prs.sh CASE LABEL [GENOTYPES_VCF]"
[[ -n $PRS_ID ]] || die "PRS_ID is not set: which PRS? e.g. docker run -e PRS_ID=PGS003866 ..."
case_id=$1; name=$2
valid_name "$case_id" CASE; valid_name "$name" LABEL; valid_name "$PRS_ID" PRS_ID
work="$WORK_ROOT/$case_id/$PRS_ID/$name"; res="$work/out"
# one run of this case, PRS and label at a time (run_pipeline.sh takes the same lock)
lock "$WORK_ROOT/$case_id/$PRS_ID/$name.lock" "case $case_id, PRS $PRS_ID, label $name"
need_file "$res/input_info.json" "run_pipeline.sh output for case $case_id, PRS $PRS_ID, label $name"
need_file "$res/clean_dir" "run_pipeline.sh output (clean folder) for case $case_id, PRS $PRS_ID, label $name"
clean=$(cat "$res/clean_dir")
pre="$clean/genotypes.pre_imputation.vcf.gz"
original="$clean/input.vcf.gz"          # the person's input before cleaning
vcf=${3:-$pre}
need_file "$vcf" "genotypes to score"
need_file "$pre" "cleaned genotypes (for the PCA)"
need_file "$original" "the input before cleaning"
build=$(json_get "$res/input_info.json" build)
[[ $build == not_applicable ]] && build=$FASTQ_ALIGN_BUILD
variants="$res/score_variants.$build.tsv"
fasta=$(build_var FASTA "$build")
need_file "$fasta.fai" "$build genome FASTA + .fai"
refpop=$(build_var REFPOP "$build"); king=$(build_var REFPOP_KING "$build"); highld=$(build_var HIGH_LD "$build")
need_file "$variants" "score variants for $build"
need_file "$refpop.pgen" "$build reference population (.pgen/.pvar.zst/.psam)"
need_file "$king" "$build reference population related-people list (king.cutoff.out.id)"
need_file "$highld" "$build high-LD region list (reference/pca/)"
log "PRS $PRS_ID for case $case_id, label $name ($build), genotypes: $([[ $vcf == "$pre" ]] && echo "the cleaned file" || echo "the file given")"
# methods to run and report (METHODS, Round 74)
parse_methods
for m in ${ours_methods//,/ }; do   # Global ranks in ALL, MiddleEast in MID; FullAdj_ fits on ALL
  need_sets=""
  if [[ $m == *_Global || $m == FullAdj_* ]]; then need_sets+=" ALL"; fi
  if [[ $m == *_MiddleEast ]]; then need_sets+=" MID"; fi
  for s in $need_sets; do
    [[ " $REFPOP_SETS " == *" $s "* ]] || die "method $m needs the reference set $s in REFPOP_SETS (now '$REFPOP_SETS')"
  done
done
ours=$([[ -n $ours_methods ]] && echo yes || echo no)
# progress: steps 1-2 always, 3-8 our methods, the last one the PGS Catalog method
n_steps=2; [[ $ours == yes ]] && n_steps=$((n_steps + 6)); [[ $run_pgsc == yes ]] && n_steps=$((n_steps + 1))
k=0; next_step() { k=$((k + 1)); step "$k" "$n_steps" "$@"; }
log "methods: $METHODS"

run_plink() {  # run_plink LOGNAME args...  (keeps plink2's output, shows it on failure)
  local logname=$1; shift
  plink2 "$@" > "$out/$logname.stdout" 2>&1 || { cat "$out/$logname.stdout" >&2; die "plink2 failed ($logname)"; }
}
P="$PIPELINE_DIR"

# 1. variants-only input? (one person and not a single 0/0 genotype); worked out
#    once per input and kept in the clean folder
next_step "checking the input: variants only? WGS or exome?"
if [[ ! -s "$clean/variants_only.txt" ]]; then
  n_samples=$(bcftools query -l "$pre" | wc -l)
  n_homref=$(bcftools view -H -i 'GT="RR"' "$pre" | wc -l)
  v=no; [[ $n_samples == 1 && $n_homref == 0 ]] && v=yes
  vt=$(mktemp "$clean/variants_only.txt.XXXXXX")   # own temp file: runs at the same time never mix
  echo "$n_samples $v" > "$vt" && mv -f "$vt" "$clean/variants_only.txt"
fi
read -r n_samples variants_only < "$clean/variants_only.txt"
case $FILL_HOM_REF in
  auto) fill=$variants_only ;;
  yes)  fill=yes; [[ $n_samples == 1 ]] || die "FILL_HOM_REF=yes needs a one-person file" ;;
  no)   fill=no ;;
  *)    die "FILL_HOM_REF must be auto, yes or no (got '$FILL_HOM_REF')" ;;
esac
vcf_opts=(); [[ $variants_only == yes ]] && vcf_opts=(--vcf-allow-no-nonvar)

# 1b. before any 0/0 fill (auto or forced): WGS or exome? (user decision, Round 53)
#     From the number of variant records (bcftools index -n) and the input's
#     header lines (bcftools view -h; not ##contig/INFO/FORMAT/FILTER/ALT):
#       count >= SEQTYPE_WGS_MIN_VARIANTS -> WGS; <= SEQTYPE_EXOME_MAX_VARIANTS -> exome; between -> unclear
#       header: words like exome/WES/capture/bait/target/.bed -> exome; wgs/whole genome -> WGS;
#               both or none -> no say
#       a header that says the opposite of the count -> unclear
#     WGS: fill everywhere. Exome or unclear: fill only inside CAPTURE_BED;
#     without CAPTURE_BED the run stops.
seq_type=""; seq_count=""; seq_header=""; seq_lines=""; capture=""
if [[ $fill == yes ]]; then
  seq_count=$(bcftools index -n "$pre")
  hdr=$( { [[ $(json_get "$res/input_info.json" format) == vcf ]] && json_get "$res/input_info.json" files; } \
        | while read -r f; do [[ -n $f ]] && bcftools view -h "$f" | grep '^##' | grep -viE '^##(contig|INFO|FORMAT|FILTER|ALT)='; done || true)
  ex=$(grep -iE 'exome|\bwes\b|capture|bait|targets?\b|\.bed\b' <<< "$hdr" || true)
  wg=$(grep -iE 'wgs|whole[ _-]?genome' <<< "$hdr" || true)
  seq_header=none
  [[ -n $ex && -z $wg ]] && seq_header=exome
  [[ -z $ex && -n $wg ]] && seq_header=WGS
  [[ -n $ex && -n $wg ]] && seq_header=both
  seq_lines=$(printf '%s\n%s\n' "$ex" "$wg" | awk 'NF && n < 5 {print substr($0, 1, 200); n++}')
  seq_type=unclear
  if (( seq_count >= SEQTYPE_WGS_MIN_VARIANTS )) && [[ $seq_header != exome ]]; then seq_type=WGS; fi
  if (( seq_count <= SEQTYPE_EXOME_MAX_VARIANTS )) && [[ $seq_header != WGS ]]; then seq_type=exome; fi
  log "WGS or exome: $seq_type ($seq_count variant records; header says: $seq_header)"
  [[ -n $seq_lines ]] && log "header lines used: $seq_lines"
  if [[ $seq_type != WGS ]]; then
    [[ -n $CAPTURE_BED ]] || die "0/0 fill needs WGS, but this input is $seq_type ($seq_count variant records; header: $seq_header). \
For an exome, give its capture regions: -e CAPTURE_BED=/app/data/uploads/CASE/<capture>.bed (the fill is then made only inside them); \
or score without the fill: --nofill / FILL_HOM_REF=no"
    need_file "$CAPTURE_BED" "capture regions BED (CAPTURE_BED)"
    capture=$CAPTURE_BED
    log "fill only inside the capture regions: $capture"
  fi
fi
run=prs
[[ $fill == yes ]] && run=prs_fill
[[ $variants_only == yes && $fill == no ]] && run=prs_nofill
if [[ -n $RUN_TAG ]]; then   # a second result next to the first, e.g. prs_fill_mid5
  valid_name "$RUN_TAG" RUN_TAG
  run="${run}_$RUN_TAG"
fi
out="$work/$run"; final="$RESULTS_ROOT/$case_id/$PRS_ID/$name/$run"
rm -rf "$out"; mkdir -p "$out"
if [[ $ours == yes ]]; then rm -rf "$final"; mkdir -p "$final"; fi   # only the PGS Catalog method: our earlier result is kept
log "variants-only input (no 0/0 in the file): $variants_only; fill 0/0: $fill (FILL_HOM_REF=$FILL_HOM_REF)"
python3 - "$out/run_info.json" "$case_id" "$PRS_ID" "$name" "$run" "$build" "$variants_only" "$FILL_HOM_REF" "$fill" \
  "$seq_type" "$seq_count" "$seq_header" "$seq_lines" "$capture" <<'EOF'
import json, sys
o, case, pgs, label, run, build, vo, setting, fill, st, sc, sh, sl, cap = sys.argv[1:]
d = {"case": case, "prs_id": pgs, "label": label, "run": run, "build": build,
     "variants_only_input": vo == "yes", "FILL_HOM_REF": setting, "filled_0/0": fill == "yes"}
if fill == "yes":
    d["sequencing_check"] = {"type": st, "variant_records": int(sc), "header_says": sh,
                             "header_lines": [l for l in sl.split("\n") if l],
                             "fill_inside_capture_only": cap or None}
json.dump(d, open(o, "w"), indent=2)
EOF

# 2. the reference sets (ALL, MID) from the .psam label column, with plink2
#    (user decision, audit row 3): ALL = everyone, otherwise --keep-if LABEL == SET.
#    set_<SET>.keep = the IIDs, one per line
next_step "reference sets ($REFPOP_SETS) from the reference panel (plink2)"
for s in $REFPOP_SETS; do
  kif=(); [[ $s == ALL ]] || kif=(--keep-if "$REFPOP_LABEL_COLUMN == $s")
  run_plink set_$s --psam "$refpop.psam" "${kif[@]}" --write-samples --out "$out/set_$s"
  awk 'NR == 1 {for (i = 1; i <= NF; i++) if ($i == "IID" || $i == "#IID") c = i; next} {print $c}' \
    "$out/set_$s.id" > "$out/set_$s.keep"
  log "reference set $s: $(wc -l < "$out/set_$s.keep") people"
done

# 3. score variants: usable weight-file variants, effect allele on the genome's strand
python3 "$P/prs_helpers.py" score_all "$variants" "$out"

# Variant IDs, chromosome without "chr":
#   scoring (person, reference): CHROM:POS:REF:ALT, alleles as written in each file
#   (Round 72: no indel is left-aligned, as PGS Catalog matches them; REF checked
#   against the genome in cleaning), so an insertion A>AT and a deletion AT>A at one
#   position keep different IDs (Round 46).
#   PCA (SNPs only): CHROM:POS:allele1:allele2 in alphabetical order, so the
#   reference population's REF/ALT order does not matter.
# Variants with an allele longer than 100 letters (no score variant is that long)
# are removed from the person's genotypes before plink2 reads them (short_vcf);
# in the reference they get no ID and are never extracted. So any allele
# length works and no two variants end up without an ID (Round 46).
maxlen=$MAXLEN   # lib.sh (user decision: 100)
ids=("${PCA_IDS[@]}")
sids=(--set-all-var-ids '@:#:$r:$a' --new-id-max-allele-len "$maxlen" missing --output-chr 26)
short_vcf() {  # short_vcf IN OUT: the VCF without variants whose alleles are longer than
               # maxlen, and without exact duplicate records
  bcftools view -e "strlen(REF)>$maxlen || strlen(ALT)>$maxlen" "$1" -Ou \
    | bcftools norm -d exact -Oz -o "$2" && bcftools index -f -t "$2"
}
oc=26; [[ -n $(chr_prefix "$fasta") ]] && oc=chrM     # chromosome names as in the FASTA
capkey=""; capbed=()
if [[ -n $capture ]]; then   # capture regions with the FASTA's chromosome names
  # plain or gzipped/bgzipped BED (zcat -f reads both, Round 79)
  zcat -f "$capture" | awk -v p="$(chr_prefix "$fasta")" 'BEGIN {FS = OFS = "\t"} /^(#|track|browser)/ {next} {sub(/^chr/, "", $1); $1 = p $1; print}' \
    > "$out/capture.bed"
  capbed=("$out/capture.bed"); capkey="_cap$(md5sum < "$out/capture.bed" | cut -c1-8)"
fi

# the person's cleaned genotypes as a plink2 file set, made once per input
pall="$clean/person_all"
lock "$pall.lock" "the person's genotypes of label $name"   # shared by every PRS of this input
if [[ ! -s "$pall.pgen" ]]; then
  short_vcf "$pre" "$out/pre.short.vcf.gz"
  run_plink person_all --vcf "$out/pre.short.vcf.gz" "${vcf_opts[@]}" --make-pgen --out "$out/person_all"
  for x in pvar psam pgen; do mv "$out/person_all.$x" "$pall.$x"; done    # .pgen last: it marks "done"
  rm -f "$out/pre.short.vcf.gz"*
fi
unlock "$pall.lock"

# ===== our methods (any of them in METHODS): steps 3b-8 =====
if [[ $ours == yes ]]; then
# the person's genotypes to score: only the score positions
next_step "the person's genotypes at the score sites$([[ $fill == yes ]] && echo ", missing ones filled 0/0")"
if [[ $vcf == "$pre" ]]; then
  src=(--pfile "$pall")
else
  short_vcf "$vcf" "$out/person.short.vcf.gz"
  src=(--vcf "$out/person.short.vcf.gz" "${vcf_opts[@]}")
fi
if [[ $fill == yes ]]; then   # 0/0 filled at score sites missing from the file (variants-only input)
  run_plink person_sites "${src[@]}" --extract range "$out/score_positions.txt" \
    --output-chr $oc --export vcf bgz --out "$out/person_sites"
  bcftools index -f -t "$out/person_sites.vcf.gz"
  python3 "$P/fill_hom_ref.py" "$out/person_sites.vcf.gz" "$out/score_sites.tsv" "$out/person_score.vcf.gz" \
    "$out/fill_score.json" "$original" "${capbed[@]}"
  run_plink person --vcf "$out/person_score.vcf.gz" "${vcf_opts[@]}" "${sids[@]}" --make-bed --out "$out/person"
else
  run_plink person "${src[@]}" --extract range "$out/score_positions.txt" "${sids[@]}" --make-bed --out "$out/person"
fi
# variants where the person has a called genotype (for the counts: a missing one is
# scored with the set's allele frequency, Round 61)
run_plink person_called --bfile "$out/person" --geno 0 --write-snplist --out "$out/person_called"

# 4. reference genotypes at the score variants (everyone; sets are chosen with --keep),
#    in the same form as the person's data, all within plink2 (Round 48):
#    multiallelic records split, indels as written in the panel (Round 72: not
#    left-aligned, as pgsc_calc), then only records whose CHROM:POS:REF:ALT is one of the person's
#    own variants at the score positions (person.bim IDs; as pgsc_calc scores the
#    reference on the variants matched in the target, Round 60), exact duplicates
#    removed (first kept). SNP score sites are read at their exact position, indel
#    sites within +-250 bp (score_windows.txt).
next_step "reference people's genotypes at the score sites (plink2)"
run_plink ref_cad_split --pfile "$refpop" vzs --extract range "$out/score_windows.txt" \
  --make-pgen multiallelics=- --out "$out/ref_cad_split"
cut -f2 "$out/person.bim" | sort -u > "$out/person_ids.txt"
run_plink ref_cad --pfile "$out/ref_cad_split" "${sids[@]}" --extract "$out/person_ids.txt" \
  --rm-dup force-first --make-bed --out "$out/ref_cad"
rm -f "$out"/ref_cad_split.{pgen,pvar,psam}

# 5. the score file used (user decision, audit row 1): matched by PGS Catalog's
#    pgscatalog-match (pgsc_calc defaults: multiallelic dropped, strand flips checked;
#    A/T and C/G KEPT with --keep_ambiguous, user Round 56: assumed on the weights'
#    strand), limited with --filter_IDs to the person's variants the reference has
#    (a missing genotype is kept and scored with the set's allele frequency, as
#    pgsc_calc does, Round 61). --min_overlap 0: our method never stopped on low
#    overlap (PGSC_MIN_OVERLAP is for the PGS Catalog method).
#    score_file.tsv = SNP A1 A2 BETA P (A2 = the person's other allele) for both tools.
comm -12 <(sort "$out/person_ids.txt") <(cut -f2 "$out/ref_cad.bim" | sort) > "$out/match_filter_ids.txt"
next_step "matching the weights to the person's variants (pgscatalog-match)"
rm -rf "$out/match"; mkdir -p "$out/match"
"$PGSC_BIN/pgscatalog-match" --dataset person --scorefile "$res/scorefile_match.$build.txt.gz" \
  --target "$out/person.bim" --min_overlap 0 --filter_IDs "$out/match_filter_ids.txt" --keep_ambiguous \
  --outdir "$out/match" --combined > "$out/match/match.log" 2>&1 \
  || { tail -20 "$out/match/match.log" >&2; die "pgscatalog-match failed"; }
msf=$(first_file "$out"/match/person_ALL_additive_*.scorefile.gz) \
  || die "pgscatalog-match wrote no score file (see $out/match/match.log)"
awk 'BEGIN {OFS = "\t"} NR == FNR {a[$2] = $5 " " $6; next}
     FNR == 1 {print "SNP", "A1", "A2", "BETA", "P"; next}
     {split(a[$1], x, " "); print $1, $2, (x[1] == $2 ? x[2] : x[1]), $3, 1}' \
  "$out/person.bim" <(zcat "$msf") > "$out/score_file.tsv"
cp "$out"/match/person_summary.csv "$out/match_summary.csv"
# counts per weight-file row (Round 60), from pgscatalog-match's per-row log (its best
# match for each row): not in the person's file = unmatched; excluded by --filter_IDs =
# the reference panel does not have it (person_genotype_missing stays 0 since Round 61:
# those are scored, counted in used_missing_genotype_scored_from_frequency)
python3 - "$out" "$variants" <<'EOF'
import csv, gzip, json, sys
o, sv = sys.argv[1:]
usable = {int(r["row"]) - 1 for r in csv.DictReader(open(sv), delimiter="\t") if r["status"] == "ok"}
called = {l.strip() for l in open(f"{o}/person_called.snplist") if l.strip()}
best = {}
for r in csv.DictReader(gzip.open(f"{o}/match/person_log.csv.gz", "rt")):
    k = int(r["row_nr"])
    if k in usable and (r["match_status"] == "unmatched" or r["best_match"] == "true"):
        best[k] = r
c = {"usable": len(usable), "not_in_person": len(usable) - len(best), "person_genotype_missing": 0,
     "not_in_reference": 0, "ambiguous_AT_CG": 0, "excluded_other": 0, "used": 0, "ambiguous_AT_CG_used": 0,
     "used_missing_genotype_scored_from_frequency": 0}
for r in best.values():
    st = r["match_status"]
    if st == "unmatched":
        c["not_in_person"] += 1
    elif st == "matched":
        c["used"] += 1
        c["ambiguous_AT_CG_used"] += r["ambiguous"] == "true"
        c["used_missing_genotype_scored_from_frequency"] += r["ID"] not in called
    elif r["match_IDs"] == "false":
        c["not_in_reference"] += 1
    elif r["ambiguous"] == "true":
        c["ambiguous_AT_CG"] += 1
    else:
        c["excluded_other"] += 1   # multiallelic or duplicate (see pgscatalog_match_summary)
n_file = sum(1 for _ in open(f"{o}/score_file.tsv")) - 1
if n_file != c["used"]:
    sys.exit(f"counts: {c['used']} matched rows but {n_file} variants in score_file.tsv")
# coverage weight W (Round 73): the share of the score's weight that was measured,
#   W = sum |weight| of rows scored with a called genotype / sum |weight| of every row
# of the weight file. Missing: rows not in the person's file, not in the reference
# panel, left out for any other reason, or scored from the allele frequency because the
# genotype is missing (./.). Absolute values, so positive and negative weights do not
# cancel and W is between 0 and 1.
def wabs(x):
    try:
        return abs(float(x))
    except ValueError:
        return 0.0
wt = {int(r["row"]) - 1: wabs(r["effect_weight"]) for r in csv.DictReader(open(sv), delimiter="\t")}
w_total = sum(wt.values())
w_used = sum(wt[k] for k, r in best.items()
             if r["match_status"] == "matched" and r["ID"] in called)
c["weight_abs_total"] = w_total
c["weight_abs_measured"] = w_used
c["coverage_weight_W"] = w_used / w_total if w_total > 0 else None
c["pgscatalog_match_summary"] = list(csv.DictReader(open(f"{o}/match_summary.csv")))
# match rate (Round 80, user): variants used WITH a called genotype / every variant of
# the weight file (a ./. scored from the allele frequency does not count)
c["weight_file_variants"] = len(wt)
c["used_with_genotype"] = c["used"] - c["used_missing_genotype_scored_from_frequency"]
c["match_rate"] = c["used_with_genotype"] / len(wt) if wt else 0.0
json.dump(c, open(f"{o}/score_used_counts.json", "w"), indent=2)
print(f"score variants: used {c['used']} of {c['usable']} (pgscatalog-match)", file=sys.stderr)
EOF
# match rate rule (Round 78): below MATCH_STOP the run stops; below MATCH_WARN a warning
read -r m_txt m_used m_all m_level < <(python3 -c 'import json, sys
c = json.load(open(sys.argv[1])); r = c["match_rate"]
lev = "stop" if r < float(sys.argv[2]) else "warn" if r < float(sys.argv[3]) else "ok"
print(f"{100 * r:.1f}%", c["used_with_genotype"], c["weight_file_variants"], lev)' "$out/score_used_counts.json" "$MATCH_STOP" "$MATCH_WARN")
if [[ $m_level == stop ]]; then
  die "match rate $m_txt ($m_used of $m_all score variants with a genotype) is below MATCH_STOP ($MATCH_STOP): run stopped"
elif [[ $m_level == warn ]]; then
  log "WARNING: match rate $m_txt ($m_used of $m_all score variants with a genotype) is below MATCH_WARN ($MATCH_WARN)"
fi

# 6. raw scores, per set, with both tools
next_step "raw scores of the person and the reference people (plink2, PRSice-2)"
for s in $REFPOP_SETS; do
  run_plink freq_$s --bfile "$out/ref_cad" --keep "$out/set_$s.keep" --freq --out "$out/freq_$s"
  # plink2: columns 1 = ID, 2 = effect allele, 4 = weight
  run_plink plink2_person_$s --bfile "$out/person" --read-freq "$out/freq_$s.afreq" \
    --score "$out/score_file.tsv" 1 2 4 header --out "$out/plink2_person_$s"
  run_plink plink2_ref_$s --bfile "$out/ref_cad" --keep "$out/set_$s.keep" --read-freq "$out/freq_$s.afreq" \
    --score "$out/score_file.tsv" 1 2 4 header --out "$out/plink2_ref_$s"
done
prsice() {  # prsice OUT TARGET [extra options]; --keep-ambig: A/T and C/G kept (user, Round 56), as in plink2
  local o=$1 t=$2; shift 2
  "$PRSICE_BIN" --base "$out/score_file.tsv" --target "$t" "$@" \
    --snp SNP --a1 A1 --a2 A2 --stat BETA --beta --pvalue P \
    --no-clump --no-regress --fastscore --bar-levels 1 --keep-ambig \
    --out "$o" > "$o.stdout" 2>&1 || { cat "$o.stdout" >&2; die "PRSice-2 failed ($o)"; }
}
# PRSice-2 fills a missing genotype from the allele frequency of the people it scores
# (its default); so the person is scored together with each set's people, as plink2
# uses the set's frequency (--read-freq) for the person (Round 61)
plink --bfile "$out/ref_cad" --bmerge "$out/person" --make-bed --allow-no-sex --out "$out/both" \
  > "$out/both.stdout" 2>&1 || { tail -20 "$out/both.stdout" >&2; die "plink could not merge the person with the reference"; }
pid=$(awk '{print $2; exit}' "$out/person.fam")
for s in $REFPOP_SETS; do
  { cat "$out/set_$s.keep"; echo "$pid"; } > "$out/prsice_keep_$s.txt"
  prsice "$out/prsice_$s" "$out/both" --keep "$out/prsice_keep_$s.txt" --ignore-fid
done

# 7. PCA on the unrelated reference people (pgsc_calc settings).
#    Normal input (or FILL_HOM_REF=no): only variants the person has.
#    Variants-only input with fill: all reference PCA variants, the person's
#    missing ones filled as 0/0 (where the original input has no record).
#    Made once and reused (see the top): the cache key covers the reference
#    files and every PCA setting.
next_step "PCA: the person and the reference people on the reference PCs"
pca_key=$(pca_key "$build"); pc_last=$((5 + PCA_N)); keep_pca=$PCA_KEEP   # lib.sh
proj_person() {  # proj_person DIR REFDIR: person's PCs from DIR/person_pca
  run_plink proj_person --bfile "$1/person_pca" --read-freq "$2/pca.acount" \
    --score "$2/pca.eigenvec.allele" 2 5 header-read no-mean-imputation variance-standardize \
    --score-col-nums 6-$pc_last --out "$1/proj_person"
}
if [[ $fill == yes ]]; then
  refc=$(pca_ref_cache "$build")
  pcp="$clean/pca_fill_$pca_key$capkey"
  lock "$pcp.lock" "the person's PCs of label $name"
  if [[ ! -e "$pcp/done" ]]; then
    t=$(mktemp -d "$clean/tmp.XXXXXX")
    run_plink person_pca_in --pfile "$pall" --extract range "$refc/pca_sites.positions" \
      --output-chr $oc --export vcf bgz --out "$t/person_pca_in"
    bcftools index -f -t "$t/person_pca_in.vcf.gz"
    python3 "$P/fill_hom_ref.py" "$t/person_pca_in.vcf.gz" "$refc/pca_sites.tsv" "$t/person_pca.vcf.gz" \
      "$t/fill_pca.json" "$original" "${capbed[@]}"
    run_plink person_pca --vcf "$t/person_pca.vcf.gz" "${vcf_opts[@]}" "${ids[@]}" \
      --extract range "$refc/pca_sites.positions" --make-bed --out "$t/person_pca"
    proj_person "$t" "$refc"
    finish_cache "$t" "$pcp" proj_person.sscore fill_pca.json
  else
    log "person's PCs (fill): reused ($pcp)"
  fi
  unlock "$pcp.lock"
  for f in $keep_pca; do cp "$refc/$f" "$out/"; done
  cp "$pcp/proj_person.sscore" "$pcp/fill_pca.json" "$out/"
else
  pcp="$clean/pca_nofill_$pca_key"
  lock "$pcp.lock" "the PCA of label $name"
  if [[ ! -e "$pcp/done" ]]; then
    t=$(mktemp -d "$clean/tmp.XXXXXX")
    # the person's variants with plink2's frequencies and missingness (pgscatalog-intersect's target)
    run_plink person_pca0 --pfile "$pall" "${ids[@]}" --freq --missing vcols=fmissdosage,fmiss \
      --make-just-pvar --out "$t/person_pca0"
    gzip -f "$t/person_pca0.afreq" "$t/person_pca0.vmiss"
    awk '!/^#/ {print $1 "\t" $2 "\t" $2}' "$t/person_pca0.pvar" > "$t/person_pca.positions"
    pca_reference "$build" "$t" "$t/person_pca0.pvar" --extract range "$t/person_pca.positions"
    run_plink person_pca --pfile "$pall" "${ids[@]}" --extract range "$t/pca_sites.positions" \
      --make-bed --out "$t/person_pca"
    proj_person "$t" "$t"
    finish_cache "$t" "$pcp" $keep_pca proj_person.sscore
  else
    log "PCA (no fill, this input's variants): reused ($pcp)"
  fi
  unlock "$pcp.lock"
  for f in $keep_pca proj_person.sscore; do cp "$pcp/$f" "$out/"; done
fi

# 8. our methods (adjustment, ranking set), z-score and rank percentiles, bands,
#    summary; PCA plot (Round 74)
next_step "methods ${ours_methods//,/, }: percentiles, bands; PCA plot"
python3 "$P/score_percentiles.py" --dir "$out" --variants "$variants" --n-pcs "$PCA_N" \
  --prs-info "$res/prs_info.json" --pcs-per-set "$PCS_PER_SET" --methods "${ours_methods// /,}" \
  --psam "$refpop.psam" --label-column "$REFPOP_LABEL_COLUMN" --sets $REFPOP_SETS --qc "$res/qc.json"
python3 "$P/pca_plot.py" "$out/pca_plot.tsv" "$out/pca_plot.png" "$PRS_ID $case_id $name" \
  || die "the PCA plot could not be drawn (pca_plot.py, matplotlib)"
cp "$out/prs_result.json" "$out/reference_scores_by_method.tsv" \
  "$out/score_file.tsv" "$out/match_summary.csv" "$out/pca_plot.tsv" "$out/pca_plot.png" "$final/"
log "PRS done: $final/prs_result.json"
fi   # ===== end of our method =====

# 9. PGS Catalog method (PGSC_EMP_NearestPop in METHODS; Round 54): pgsc_calc's steps with PGS
#    Catalog's tools (pgsc_method.sh), on the same prepared genotypes. With the fill:
#    the person's records at the score sites and the PCA reference sites, missing ones
#    filled 0/0 (same rule as above: WGS check, CAPTURE_BED, original input).
if [[ $run_pgsc == yes ]]; then
  next_step "PGS Catalog method (pgsc_calc's steps; its own progress lines follow)"
  wf=$(json_get "$res/weight_files.json" "$build")
  [[ -n $wf ]] || die "PGS Catalog method: no $PRS_ID weight file for $build in $WEIGHTS_DIR (it does not lift positions)"
  prun=pgsc${run#prs}                       # pgsc, pgsc_fill, pgsc_nofill (+ _RUN_TAG)
  pout="$work/$prun"; pfinal="$RESULTS_ROOT/$case_id/$PRS_ID/$name/$prun"
  pvcf=$vcf
  if [[ $fill == yes ]]; then
    refc=$(pca_ref_cache "$build")
    cat "$out/score_sites.tsv" "$refc/pca_sites.tsv" > "$out/pgsc_sites.tsv"
    awk 'BEGIN {OFS = "\t"} {print $1, $2, $2}' "$out/pgsc_sites.tsv" > "$out/pgsc_positions.txt"
    run_plink pgsc_sites --pfile "$pall" --extract range "$out/pgsc_positions.txt" \
      --output-chr $oc --export vcf bgz --out "$out/pgsc_sites"
    bcftools index -f -t "$out/pgsc_sites.vcf.gz"
    python3 "$P/fill_hom_ref.py" "$out/pgsc_sites.vcf.gz" "$out/pgsc_sites.tsv" "$out/pgsc_input.vcf.gz" \
      "$out/fill_pgsc.json" "$original" "${capbed[@]}"
    pvcf="$out/pgsc_input.vcf.gz"
  fi
  bash "$P/pgsc_method.sh" "$pout" "$pfinal" "$pvcf" "$build" "$wf" "$case_id" PGSC_EMP_NearestPop "$res/qc.json"
  if [[ -s "$out/fill_pgsc.json" ]]; then cp "$out/fill_pgsc.json" "$pfinal/"; fi
fi
