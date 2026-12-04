#!/usr/bin/env bash
# PGS Catalog method (Round 54, user decision): the steps of the PGS Catalog Calculator
# (pgsc_calc, commit 72ee54f) run directly, without Nextflow, with PGS Catalog's own
# tools (pgscatalog-format/-match/-intersect/-relabel/-aggregate/-ancestry-adjust,
# fraposa) and plink2. Each step copies the command of the pgsc_calc module named
# next to it, with pgsc_calc's default settings (nextflow.config).
#
# Called by 12_score_prs.sh when PGSC_EMP_NearestPop is in METHODS; it gets the person's genotypes
# already prepared there (cleaned, and for variants-only input filled with 0/0 at the
# score sites and the PCA reference sites).
#
# Usage: pgsc_method.sh OUT_DIR FINAL_DIR PERSON_VCF_GZ BUILD WEIGHT_FILE CASE METHODS [QC_JSON]
#   QC_JSON      the input's qc.json: copied into pgsc_result.json ("qc", Round 71)
#   METHODS      comma list of this script's methods (Round 74): PGSC_EMP_NearestPop
#   OUT_DIR      intermediate files
#   FINAL_DIR    results: pgsc_pgs.txt.gz, pgsc_popsimilarity.txt.gz, pgsc_info.json.gz,
#                pgsc_result.json (the person's row), pgsc_scorefile.txt.gz (variants used),
#                match_summary.tsv
source "$(dirname "$0")/lib.sh"
[[ $# -eq 7 || $# -eq 8 ]] || die "usage: pgsc_method.sh OUT_DIR FINAL_DIR PERSON_VCF_GZ BUILD WEIGHT_FILE CASE METHODS [QC_JSON]"
d=$1; final=$2; vcf=$3; build=$4; weights=$5; case_id=$6; methods=$7; qc=${8:-}
[[ -z $qc ]] || qc=$(cd "$(dirname "$qc")" && pwd)/$(basename "$qc")   # the script changes folder below
# METHODS -> pgscatalog-ancestry-adjust's normalisation methods (-n)
norm=()
IFS=, read -ra adj_list <<< "$methods"
for a in "${adj_list[@]}"; do
  case $a in
    PGSC_EMP_NearestPop) norm+=(empirical) ;;
    *) die "PGS Catalog method: unknown method '$a' (use PGSC_EMP_NearestPop)" ;;
  esac
done
(( ${#norm[@]} )) || die "PGS Catalog method: no method given (use PGSC_EMP_NearestPop)"
need_file "$vcf" "person's genotypes for the PGS Catalog method"
need_file "$weights" "weight file"
refpop=$(build_var REFPOP "$build"); king=$(build_var REFPOP_KING "$build"); highld=$(build_var HIGH_LD "$build")
need_file "$refpop.pgen" "$build reference population"
for t in pgscatalog-format pgscatalog-match pgscatalog-matchmerge pgscatalog-intersect pgscatalog-relabel \
         pgscatalog-aggregate pgscatalog-ancestry-adjust; do
  [[ -x $PGSC_BIN/$t ]] || die "$t not found in PGSC_BIN=$PGSC_BIN (PGS Catalog tools env)"
done
[[ -x $FRAPOSA_BIN/fraposa ]] || die "fraposa not found in FRAPOSA_BIN=$FRAPOSA_BIN"
rm -rf "$d" "$final"; mkdir -p "$d" "$final"
cd "$d"
# progress: one line per step (step, lib.sh); each tool's output goes to NAME.stdout
n_steps=9
pstep() { local n=$1; shift; step "$n" "$n_steps" "PGS Catalog method: $*"; }
pl() { local n=$1; shift
  plink2 --threads "$THREADS" --seed 31 "$@" > "$n.stdout" 2>&1 || { cat "$n.stdout" >&2; die "plink2 failed ($n)"; }; }
pt() { local n=$1 t=$2; shift 2
  "$PGSC_BIN/$t" "$@" > "$n.stdout" 2>&1 || { tail -20 "$n.stdout" >&2; die "$t failed ($n)"; }; }
tid=target          # pgsc_calc names the sampleset; one person here
export POLARS_MAX_THREADS=$THREADS

# 1. target genotypes (PLINK2_VCF); chromosome names written like the reference's
#    (pgscatalog-intersect compares them as text)
# (the pipe is cut after the first variant line on purpose: "|| true" keeps that from
#  ending the script; an empty answer stops it below)
pstep 1 "the person's genotypes (plink2)"
refchr=$(plink2 --zst-decompress "$refpop.pvar.zst" 2>/dev/null | awk '!/^#/ {print $1; exit}' || true)
[[ -n $refchr ]] || die "could not read a chromosome name from $refpop.pvar.zst"
oc=26; [[ $refchr == chr* ]] && oc=chrM
pl target --set-all-var-ids '@:#:$r:$a' --freq --missing vcols=fmissdosage,fmiss \
  --new-id-max-allele-len 100 missing --vcf "$vcf" --allow-extra-chr --output-chr $oc \
  --make-pgen vzs pvar-cols="-xheader,-maybequal,-maybefilter,-maybeinfo,-maybecm" --out ${tid}_ALL
gzip -f ${tid}_ALL.vmiss ${tid}_ALL.afreq

# 2. scoring file (FORMAT_SCOREFILES)
pstep 2 "reading the weight file (pgscatalog-format)"
mkdir -p formatted
pt format pgscatalog-format -s "$weights" -t "$build" --threads "$THREADS" -o formatted/ -l log_scorefiles.json -v
scorefile=$(first_file formatted/normalised_*) || die "pgscatalog-format wrote no scoring file (see format.stdout)"

# 3. reference vs target variants (INTERSECT_VARIANTS; pca_maf_target 0, pca_geno_miss_target 0.1)
#    Speed (user, Round 62): the reference is first cut with plink2 to the person's
#    positions, keeping every reference record there (so a multiallelic reference site is
#    still seen as one). pgsc_calc gives the whole panel; the matched variants are the
#    same, only the "reference variants" count in intersect_counts covers these positions.
pstep 3 "the person's variants in the reference panel (plink2, pgscatalog-intersect)"
plink2 --zst-decompress ${tid}_ALL.pvar.zst | awk '!/^#/ {print $1 "\t" $2 "\t" $2}' > target_positions.txt
pl ref_at_target --pfile "$refpop" vzs --extract range target_positions.txt --output-chr $oc \
  --make-just-pvar zs --out ref_at_target
pt intersect pgscatalog-intersect --ref ref_at_target.pvar.zst --target ${tid}_ALL.pvar.zst --chrom ALL \
  --maf_target 0 --geno_miss 0.1 --outdir . -v
n_int=$(sed -n '3p' intersect_counts_ALL.txt)
[[ $n_int != 0 ]] || die "no variants shared by the person and the reference (pgscatalog-intersect)"
mv matched_variants.txt.gz ${tid}_ALL_matched.txt.gz

# 4. match the scoring file to the target (MATCH_VARIANTS, MATCH_COMBINE; min_overlap PGSC_MIN_OVERLAP, pgsc_calc default 0.75)
#    --keep_ambiguous (user, Round 56: both methods use all variants; pgsc_calc's
#    keep_ambiguous parameter, default false): A/T and C/G SNPs kept, assumed on the
#    same strand as the weights (PGS Catalog's own description of the flag)
pstep 4 "matching the weights (pgscatalog-match)"
pt match pgscatalog-match --dataset $tid --scorefile "$scorefile" --target ${tid}_ALL.pvar.zst \
  --only_match --keep_ambiguous --outdir "$PWD" -v
# omit variants multi-allelic in the reference (pgsc_calc: 6th column == False)
awk 'NR > 1 && $6 == "False" { print $7 }' <(zcat ${tid}_ALL_matched.txt.gz) | gzip > filter_ids.txt.gz
pt matchmerge pgscatalog-matchmerge --dataset $tid --scorefile "$scorefile" --matches *.ipc.zst \
  --min_overlap "$PGSC_MIN_OVERLAP" --filter_IDs filter_ids.txt.gz --keep_ambiguous --outdir "$PWD" --combined -v
target_sf=$(first_file ${tid}_ALL_additive_*.scorefile.gz) || die "pgscatalog-matchmerge wrote no scoring file (see matchmerge.stdout)"

# 5. reference QC + LD thinning (FILTER_VARIANTS; geno/mind 0.1, maf 0.05, hwe 1e-4, 1000 50 0.05)
pstep 5 "reference QC and LD thinning (plink2)"
awk '($13 ~ /^True/) {print $2}' <(zcat ${tid}_ALL_matched.txt.gz) | gzip -c > shared.txt.gz
pl ref_filter --pfile "$refpop" vzs --remove "$king" --extract shared.txt.gz --max-alleles 2 \
  --snps-only just-acgt --rm-dup exclude-all --geno 0.1 --mind 0.1 --maf 0.05 --hwe 0.0001 \
  --make-pgen vzs --allow-extra-chr --autosome --freq zs --out ${build}_reference
pl ref_thin --pfile vzs ${build}_reference --indep-pairwise 1000 50 0.05 --exclude range "$highld" \
  --out reference_thinned
gzip -f reference_thinned.prune.in reference_thinned.prune.out

# 6. PCA (INTERSECT_THINNED, RELABEL_IDS, PLINK2_MAKEBED, PLINK2_ORIENT, FRAPOSA_PCA/PROJECT)
pstep 6 "PCA of the reference and projection of the person (fraposa)"
awk 'BEGIN { i=0 } NR!=FNR && FNR == 1 && i==0 { print; i++ } NR==FNR { F1[$0]; next } $2 in F1 { print }' \
  <(gunzip -c reference_thinned.prune.in.gz) <(gunzip -c ${tid}_ALL_matched.txt.gz) > ${tid}_ALL_matched_thinned.txt
cut -f 7 -d $'\t' ${tid}_ALL_matched_thinned.txt > ${tid}_shared.txt
pl thin_target --pfile ${tid}_ALL vzs --extract ${tid}_shared.txt --chr 1-22 --allow-extra-chr \
  --make-pgen --sort-vars --out ${build}_${tid}_ALL_extracted
gzip -f ${tid}_ALL_matched_thinned.txt
pt relabel_ids pgscatalog-relabel --maps ${tid}_ALL_matched_thinned.txt.gz --col_from ID_TARGET \
  --col_to ID_REF --target_file ${build}_${tid}_ALL_extracted.pvar --target_col ID \
  --dataset ${tid}.pvar --verbose --split --combined --outdir "$PWD"
relabelled=$(first_file ${tid}.pvar_ALL_relabelled*) || die "pgscatalog-relabel wrote no relabelled target variants"
pl makebed_ref --pgen ${build}_reference.pgen --psam ${build}_reference.psam --pvar ${build}_reference.pvar.zst \
  --make-bed --extract reference_thinned.prune.in.gz --out ${build}_reference_thinned
pl makebed_target --pgen ${build}_${tid}_ALL_extracted.pgen --psam ${build}_${tid}_ALL_extracted.psam \
  --pvar "$relabelled" --make-bed --out ${build}_${tid}_thinned
split -l 50000 ${build}_${tid}_thinned.fam ${tid}_split_
pl orient --bed ${build}_${tid}_thinned.bed --fam ${build}_${tid}_thinned.fam --bim ${build}_${tid}_thinned.bim \
  --alt1-allele ${build}_reference_thinned.bim 5 2 --make-bed --out ${build}_${tid}_oriented
"$FRAPOSA_BIN/fraposa" ${build}_reference_thinned --method oadp --dim_ref 10 > fraposa_pca.stdout 2>&1 \
  || { tail -20 fraposa_pca.stdout >&2; die "fraposa PCA failed"; }
for s in ${tid}_split_*; do
  "$FRAPOSA_BIN/fraposa" ${build}_reference_thinned --method oadp --dim_ref 10 \
    --stu_filepref ${build}_${tid}_oriented --stu_filt_iid "$s" --out ${build}_${tid}_oriented_$s \
    > fraposa_project_$s.stdout 2>&1 || { tail -20 fraposa_project_$s.stdout >&2; die "fraposa projection failed"; }
done

# 7. scores (RELABEL_SCOREFILES, RELABEL_AFREQ, PLINK2_SCORE; reference frequencies loaded)
pstep 7 "scores of the person and the reference (plink2)"
pt relabel_sf pgscatalog-relabel --maps ${tid}_ALL_matched.txt.gz --col_from ID_TARGET --col_to ID_REF \
  --target_file "$target_sf" --target_col ID --dataset reference --verbose --combined --outdir "$PWD"
mv reference_ALL_relabelled.gz reference_ALL_additive_0.scorefile.gz
pt relabel_afreq pgscatalog-relabel --maps ${tid}_ALL_matched.txt.gz --col_from ID_REF --col_to ID_TARGET \
  --target_file ${build}_reference.afreq.zst --target_col ID --dataset ${tid}.afreq --verbose --combined --outdir "$PWD"
afreq=$(first_file ${tid}.afreq*relabelled*) || die "pgscatalog-relabel wrote no relabelled reference frequencies"
ncol=$(zcat "$target_sf" | awk -F'\t' 'NR == 1 {n = NF} END {print n}')   # ID, effect_allele, one column per score
colnums=(); (( ncol > 3 )) && colnums=(--score-col-nums 3-$ncol)  # pgsc_calc: only with 2+ scores
cols='header-read cols=+scoresums,+denom,+fid list-variants zs'
pl score_target --extract "$target_sf" --read-freq "$afreq" --allow-extra-chr \
  --score "$target_sf" $cols "${colnums[@]}" --pfile vzs ${tid}_ALL --out ${tid}_ALL_additive_0
pl score_ref --extract reference_ALL_additive_0.scorefile.gz --read-freq ${build}_reference.afreq.zst --allow-extra-chr \
  --score reference_ALL_additive_0.scorefile.gz $cols "${colnums[@]}" --pfile vzs "$refpop" \
  --out reference_ALL_additive_0

# 8. aggregate (SCORE_AGGREGATE) and ancestry adjustment (ANCESTRY_ANALYSIS;
#    RandomForest, 5 PCs for population comparison; -n from METHODS, Round 74:
#    PGSC_EMP_NearestPop = empirical, the nearest population, no PC adjustment)
pstep 8 "ancestry: nearest population and ranking (pgscatalog-ancestry-adjust)"
pt aggregate pgscatalog-aggregate -s ${tid}_ALL_additive_0.sscore.zst reference_ALL_additive_0.sscore.zst \
  -o . -v --no-split --verify_variants
mkdir -p ref_pcs target_pcs
cp ${build}_reference_thinned.pcs ref_pcs/1.pcs
i=0; for p in ${build}_${tid}_oriented_${tid}_split_*.pcs; do cp "$p" target_pcs/$(printf '%03d' $i).pcs; i=$((i + 1)); done
pt ancestry pgscatalog-ancestry-adjust -d $tid -r reference --psam "$refpop.psam" --ref_pcs ref_pcs/1.pcs \
  --target_pcs target_pcs/*.pcs -x "$king" -p "$REFPOP_LABEL_COLUMN" -s aggregated_scores.txt.gz \
  -a RandomForest --n_popcomp 5 -n "${norm[@]}" --n_normalization 4 --outdir . -v

# 9. results
pstep 9 "results and the PRSice-2 check"
cp ${tid}_pgs.txt.gz "$final/pgsc_pgs.txt.gz"
cp ${tid}_popsimilarity.txt.gz "$final/pgsc_popsimilarity.txt.gz"
cp ${tid}_info.json.gz "$final/pgsc_info.json.gz"
cp "$target_sf" "$final/pgsc_scorefile.txt.gz"
if [[ -s ${tid}_summary.csv ]]; then cp ${tid}_summary.csv "$final/match_summary.csv"
else log "note: pgscatalog-matchmerge wrote no match summary (${tid}_summary.csv)"; fi
# 10. check (user decision): PRSice-2 scores the person with the same matched variants
#     and weights. pgsc_calc's SUM scores a missing genotype with the reference allele
#     frequency, which PRSice-2 cannot do for one person; so the check compares the
#     called genotypes only: PRSice-2 --missing SET_ZERO = plink2 no-mean-imputation
pl prsice_bed --pfile vzs ${tid}_ALL --extract "$target_sf" --make-bed --out ${tid}_prsice
pl check_called --bfile ${tid}_prsice --score "$target_sf" header-read no-mean-imputation cols=+scoresums \
  "${colnums[@]}" --out check_called
python3 - "$target_sf" ${tid}_prsice.bim prsice_base.tsv <<'EOF'
import gzip, sys
sf, bim, out = sys.argv[1:]
alleles = {l.split()[1]: l.split()[4:6] for l in open(bim)}
with gzip.open(sf, "rt") as f, open(out, "w") as o:
    next(f); o.write("SNP\tA1\tA2\tBETA\tP\n")
    for l in f:
        i, ea, w = l.rstrip("\n").split("\t")[:3]
        if i in alleles:
            a2 = [a for a in alleles[i] if a != ea]
            o.write(f"{i}\t{ea}\t{a2[0] if a2 else alleles[i][0]}\t{w}\t1\n")
EOF
"$PRSICE_BIN" --base prsice_base.tsv --target ${tid}_prsice --snp SNP --a1 A1 --a2 A2 --stat BETA --beta \
  --pvalue P --no-clump --no-regress --fastscore --bar-levels 1 --score sum --keep-ambig --missing SET_ZERO \
  --out prsice > prsice.stdout 2>&1 \
  || { tail -20 prsice.stdout >&2; die "PRSice-2 failed (check of the PGS Catalog method)"; }

# which matched variants have a called genotype (for the coverage weight W, Round 73)
pl called_miss --bfile ${tid}_prsice --missing variant-only --out called_miss

python3 - "$final" "$case_id" prsice.all_score check_called.sscore "$qc" "$target_sf" called_miss.vmiss "$scorefile" <<'EOF'
import csv, gzip, json, math, os, sys
final, case, prsice, called, qcf, target_sf, vmiss, wfile = sys.argv[1:]
def wabs(x):
    try:
        return abs(float(x))
    except (TypeError, ValueError):
        return 0.0
# coverage weight W (Round 73, as our method): sum |weight| of matched variants with a
# called genotype / sum |weight| of every row of the (formatted) weight file
vm = [l.split() for l in open(vmiss) if l.strip()]
h = [x.lstrip("#") for x in vm[0]]
called_ids = {dict(zip(h, r))["ID"] for r in vm[1:] if float(dict(zip(h, r))["F_MISS"]) == 0}
opener = gzip.open if wfile.endswith(".gz") else open
w_total = sum(wabs(r.get("effect_weight")) for r in csv.DictReader(opener(wfile, "rt"), delimiter="\t"))
w_meas = sum(wabs(list(r.values())[2]) for r in csv.DictReader(gzip.open(target_sf, "rt"), delimiter="\t")
             if list(r.values())[0] in called_ids)
W = w_meas / w_total if w_total > 0 else None
c = [l.split() for l in open(called) if l.strip()]
called_sum = float(c[1][c[0].index([h for h in c[0] if h.endswith("_SUM") and "DOSAGE" not in h][0])])
rows = list(csv.DictReader(gzip.open(f"{final}/pgsc_pgs.txt.gz", "rt"), delimiter="\t"))
person = [r for r in rows if r.get("sampleset") != "reference"]
sim = [r for r in csv.DictReader(gzip.open(f"{final}/pgsc_popsimilarity.txt.gz", "rt"), delimiter="\t")
       if r.get("sampleset") != "reference"]
p = [l.split() for l in open(prsice) if l.strip()]
prsice_sum = float(p[1][2]) if len(p) > 1 else None
def weighted_rank(wz, iid):
    """% of the closest population's unrelated reference people whose z (their SUM with that
    population's mean and SD, as Z_MostSimilarPop) is lower than wz; None if not available."""
    m = next((x for x in sim if x.get("IID") == iid), sim[0] if sim else {})
    pop = m.get("MostSimilarPop")
    info = json.load(gzip.open(f"{final}/pgsc_info.json.gz", "rt"))
    dist = next(iter((info.get("pgs") or {}).get("dist_empirical", {}).values()), {}).get(pop)
    if not dist:
        return None
    keep = {x["IID"] for x in csv.DictReader(gzip.open(f"{final}/pgsc_popsimilarity.txt.gz", "rt"), delimiter="\t")
            if x.get("sampleset") == "reference" and x.get("SuperPop") == pop and x.get("Unrelated") == "True"}
    zs = [(float(x["SUM"]) - dist["mean"]) / dist["std"] for x in rows
          if x.get("sampleset") == "reference" and x["IID"] in keep and x.get("SUM") not in (None, "")]
    return 100 * sum(v < wz for v in zs) / len(zs) if zs else None
for r in person:
    r["prsice2_SUM_called"] = prsice_sum
    r["plink2_SUM_called"] = called_sum
    # plink2 writes 6 significant digits: agree within that rounding (relative 1e-5, Round 63)
    r["plink2_equals_prsice2"] = prsice_sum is not None and abs(called_sum - prsice_sum) <= 1e-5 * max(abs(called_sum), abs(prsice_sum))
    try:
        z = float(r.get("Z_MostSimilarPop"))
    except (TypeError, ValueError):
        z = None
    if W is not None and z is not None:
        wz = W * z
        r["coverage_weighted"] = {"W": W, "z": wz, "percentile_z": 100 * 0.5 * (1 + math.erf(wz / math.sqrt(2))),
                                  "percentile_rank": weighted_rank(wz, r.get("IID"))}
json.dump({"method": "PGSC_EMP_NearestPop",
           "method_description": "PGS Catalog (pgsc_calc steps, no Nextflow): empirical, ranked among the nearest population",
           "case": case, "person": person,
           "coverage_weight": {"W": W, "weight_abs_measured": w_meas, "weight_abs_total": w_total,
                               "rule": "W = sum |weight| of matched variants with a called genotype / sum |weight| "
                                       "of every weight-file row; weighted z = W x Z_MostSimilarPop"},
           "most_similar_population": [{k: s.get(k) for k in s if k.startswith(("RF_P_", "MostSimilarPop"))} for s in sim],
           "qc": json.load(open(qcf)) if qcf and os.path.exists(qcf) else None},
          open(f"{final}/pgsc_result.json", "w"), indent=2)
def num(x, f):   # values in the PGS Catalog tables are text; empty when not computed
    try:
        return format(float(x), f)
    except (TypeError, ValueError):
        return "n/a"
for r, m in zip(person, sim):   # a short summary on the screen (Round 62/63)
    print(f"  closest population {m.get('MostSimilarPop')} (low confidence: {m.get('MostSimilarPop_LowConfidence')}); "
          f"z {num(r.get('Z_MostSimilarPop'), '+.2f')}, percentile {num(r.get('percentile_MostSimilarPop'), '.1f')}; "
          f"SUM {r.get('SUM')}; PRSice-2 check {'ok' if r['plink2_equals_prsice2'] else 'DIFFERS'}", file=sys.stderr)
EOF
log "PGS Catalog method done: $final"
