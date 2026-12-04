#!/usr/bin/env bash
# Run PRS jobs listed in a text file. Run on the HOST (WSL) from ~/prs_estimate.
#
# Usage:
#   bash run_case_v2.sh [options] JOBS.txt
#
# JOBS.txt: one job per line, 3 to 6 columns separated by spaces or tabs:
#   CASE   PRS_ID   FILE   [LABEL]   [METHODS]   [THREADS]
#   case001  PGS003866  person.bed
#   case001  PGS003866  person.vcf.gz
#   case001  PGS003867  person.vcf.gz   vcf   FullAdj_Global,PGSC_EMP_NearestPop
#   case001  PGS003866  second.vcf.gz   vcf2
#   case001  PGS003866  person.cram     Unadjusted_Global
#   case002  PGS003866  person.cram     cram  FullAdj_Global  8
# Empty lines and lines starting with # are skipped.
#   CASE    a folder in data/uploads/
#   PRS_ID  which PRS; its weight files are found by name in reference/prs_weights/
#   FILE    a file in data/uploads/CASE/ (.vcf/.vcf.gz/.bcf, .bed, .bam/.cram,
#           .fastq.gz; for paired FASTQ give R1,R2 separated by a comma).
#           FASTQ lanes: every R1 and R2, comma-separated (paired by name).
#   METHODS optional (Round 74): the methods for this job only, comma-separated, no
#           spaces (names under --methods below); without it the job uses --methods,
#           or the default. Recognised by its names, so it can stand in the 4th
#           column when there is no LABEL.
#   THREADS optional (Round 75): CPU threads for this job only (a whole number, 1-256),
#           e.g. the number of cores for a BAM/CRAM/FASTQ, whose whole-genome gVCF is
#           called THREADS pieces at a time; without it the job uses -e THREADS=N, or 2.
#   The optional columns can come in any order: METHODS is recognised by its names,
#   THREADS by being a number, anything else is the LABEL (so a label cannot be
#   only digits).
#   LABEL   optional (letters, digits, _ . - only, not only digits); default: the file's type (vcf, bed,
#           bam, fastq). Results go to data/results/CASE/PRS_ID/LABEL/. A label holds
#           one input: a second file of the same type in a case needs its own label
#           (the run stops otherwise, Round 71; it never replaces the first's results).
# CASE, PRS_ID and LABEL: letters, digits, _ . - only.
#
# For every job: step 1 (run_pipeline.sh) prepares the PRS's weights; it reuses
# the cleaning of the same file if that was already done (for any PRS; kept in
# data/work/CASE/inputs/LABEL/). Step 2 (PRS, 12_score_prs.sh) always runs.
# After a successful step 2 the PRS intermediate files (data/work/CASE/PRS_ID/TYPE/
# prs*, pgsc*) are deleted; the results stay in data/results/.
#
# Options (for every job):
#   --fill     always fill missing sites as 0/0 (FILL_HOM_REF=yes; for WGS/exome
#              variant files, also those with a few 0/0 records)
#   --nofill   never fill (FILL_HOM_REF=no)
#              default: fill only when the file has no 0/0 at all (FILL_HOM_REF=auto)
#   --methods LIST  which methods to run and report (for jobs with no METHODS column),
#              comma-separated, no spaces; the
#              first of ours is the main result (default
#              FullAdj_Global,FullAdj_MiddleEast,PGSC_EMP_NearestPop):
#              FullAdj_Global             PC adjustment fitted on all reference people,
#                                         ranked among all of them
#              FullAdj_MiddleEast         the same adjustment, ranked among the Middle
#                                         East people
#              Unadjusted_Global          no PC adjustment, ranked among all
#              Unadjusted_MiddleEast      no PC adjustment, ranked among the Middle East people
#              MidEastOnlyAdj_MiddleEast  PC adjustment fitted on the Middle East people
#                                         only, ranked among them (testing only)
#              PGSC_EMP_NearestPop        the PGS Catalog method: pgsc_calc's steps with
#                                         PGS Catalog's tools, ranked among the person's
#                                         nearest population (results in .../pgsc_fill/ etc.)
#              e.g. --methods FullAdj_Global,Unadjusted_Global
#   --redo     delete the job's earlier results and work files (that
#              CASE/PRS_ID/LABEL, and the cleaning of that CASE/LABEL) and redo both steps.
#              Not while another run uses the same input: it deletes the shared
#              folder that run may be reading (without --redo, runs at the same time
#              are safe; a changed file or setting gets a new folder anyway)
#   --as-me    run the containers as your own user (files you own; default: root, as
#              before; folders made by root earlier must then be given to you once:
#              sudo chown -R $USER data logs reference/pca reference/cram_ref_cache)
#   -e NAME=VALUE  a setting passed to the pipeline, e.g. -e THREADS=4 (repeatable);
#              -e RUN_TAG=X writes the PRS results to prs_fill_X (etc.) so earlier
#              results of the same CASE/PRS_ID/TYPE are kept
#
# Jobs files can run at the same time (e.g. two terminals): runs of one input share
# its cleaning and wait for each other where needed (locks, Round 71).
# Containers are kept, named CASE_PRS_LABEL and CASE_PRS_LABEL_prs, with the date
# and time added so a rerun never clashes. A failing job is reported and the
# next job runs; a summary is printed at the end. The input file names are never
# printed (Round 63): jobs are named by their line in the jobs file and their type.
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
usage() { awk 'NR > 1 && /^#/ {sub(/^# ?/, ""); print; next} NR > 1 {exit}' "$0"; exit 1; }

fill=auto redo=no envs=() pos=() user=() cli_methods="" cli_threads=""
m='(FullAdj_Global|FullAdj_MiddleEast|Unadjusted_Global|Unadjusted_MiddleEast|MidEastOnlyAdj_MiddleEast|PGSC_EMP_NearestPop)'
METHODS_RE="^$m(,$m)*\$"
while [[ $# -gt 0 ]]; do
  case $1 in
    --fill) fill=yes; shift ;;
    --nofill) fill=no; shift ;;
    --redo) redo=yes; shift ;;
    --as-me) user=(--user "$(id -u):$(id -g)"); shift ;;
    --methods) [[ ${2:-} =~ $METHODS_RE ]] || { echo "--methods needs a comma list (no spaces) of the method names below"; usage; }
               cli_methods=$2; shift 2 ;;
    --method|--adjust) echo "$1 is replaced by --methods (Round 74)"; usage ;;
    -e) if [[ ${2:-} == THREADS=* ]]; then cli_threads=${2#THREADS=}   # per job below (THREADS column first)
        else envs+=(-e "${2:-}"); fi; shift 2 ;;
    -h|--help) usage ;;
    -*) echo "unknown option: $1"; usage ;;
    *) pos+=("$1"); shift ;;
  esac
done
[[ ${#pos[@]} -eq 1 && -f ${pos[0]} ]] || { echo "give one jobs file (CASE PRS_ID FILE per line)"; usage; }
# each job: "LINE_NUMBER<TAB>CASE PRS FILE" (the line number names the job on screen)
mapfile -t jobs < <(tr -d '\r' < "${pos[0]}" | awk '!/^[[:space:]]*#/ && NF {print NR "\t" $0}')
[[ ${#jobs[@]} -gt 0 ]] || { echo "no jobs in ${pos[0]}"; exit 1; }

M=(-v "$ROOT/reference:/app/reference" -v "$ROOT/data:/app/data" -v "$ROOT/logs:/app/logs")
stamp() { date +%Y%m%d_%H%M%S; }

type_of() {   # file name -> vcf | bed | bam | fastq
  case $1 in
    *.vcf|*.vcf.gz|*.vcf.bgz|*.bcf) echo vcf ;;
    *.bed) echo bed ;;
    *.bam|*.cram) echo bam ;;
    *.fastq|*.fq|*.fastq.gz|*.fq.gz) echo fastq ;;
    *) echo "" ;;
  esac
}

run_job() {   # run_job JOB_LABEL CASE PRS FILE [LABEL] [METHODS] [THREADS]   (JOB_LABEL: "job N/M (line L)")
  local jl=$1 case=$2 prs=$3 fspec=$4 label=${5:-} methods=${6:-} threads=${7:-} type files=() f x
  methods=${methods:-$cli_methods}   # the job's own METHODS column, else --methods, else the default
  local menv=(); [[ -z $methods ]] || menv=(-e METHODS="$methods")
  threads=${threads:-$cli_threads}   # the job's own THREADS column, else -e THREADS=N, else the default (2)
  local tenv=(); [[ -z $threads ]] || tenv=(-e THREADS="$threads")
  IFS=, read -ra names <<< "$fspec"
  type=$(type_of "${names[0]}")
  [[ -n $type ]] || { echo "ERROR: $jl: the file is not a vcf, bed, bam/cram or fastq" >&2; return 1; }
  label=${label:-$type}
  for x in "$case" "$prs" "$label"; do   # folder names: nothing that leaves data/
    [[ $x =~ ^[A-Za-z0-9_.-]+$ && $x != . && $x != .. ]] || { echo "ERROR: $jl: '$x': CASE, PRS_ID and LABEL use letters, digits, _ . - only" >&2; return 1; }
  done
  for f in "${names[@]}"; do
    [[ $(type_of "$f") == "$type" ]] || { echo "ERROR: $jl: mixed file types" >&2; return 1; }
    [[ $f != */* ]] || { echo "ERROR: $jl: give the file name only (a file in data/uploads/$case/)" >&2; return 1; }
    [[ -s "$ROOT/data/uploads/$case/$f" ]] || { echo "ERROR: $jl: its file is not in data/uploads/$case/" >&2; return 1; }
    files+=("/app/data/uploads/$case/$f")
  done
  local res="data/results/$case/$prs/$label" work="data/work/$case/$prs/$label" name="${case}_${prs}_${label}"
  local inputs="data/work/$case/inputs/$label"
  echo; echo "=== $jl: $case / $prs / $label"

  if [[ $redo == yes ]]; then
    # the cleaning of a file (shared by its PRSs) is deleted once per run, not again
    # for the next PRS of the same file (Round 62)
    local del=("/app/$res" "/app/$work")
    [[ -n ${cleaned_redo[$case/$label]:-} ]] || { del+=("/app/$inputs"); cleaned_redo[$case/$label]=1; }
    echo "--- deleting earlier results and work files of $case / $prs / $label"
    docker run --rm "${user[@]}" -v "$ROOT/data:/app/data" prs_estimate rm -rf "${del[@]}" || return 1
  fi

  # step 1: weights, and cleaning unless already done for this file
  echo "--- step 1: weights and cleaning (cleaning is reused if already done for this file)${threads:+; threads: $threads}"
  docker run --name "${name}_$(stamp)" "${user[@]}" "${M[@]}" -e PRS_ID="$prs" "${envs[@]}" "${tenv[@]}" prs_estimate \
    bash /app/pipeline/run_pipeline.sh "$case" "$label" "${files[@]}" || return 1

  # step 2: PRS
  echo "--- step 2: PRS (fill: $fill${methods:+; methods: $methods}${threads:+; threads: $threads})"
  docker run --name "${name}_prs_$(stamp)" "${user[@]}" "${M[@]}" -e PRS_ID="$prs" -e FILL_HOM_REF="$fill" "${envs[@]}" "${menv[@]}" "${tenv[@]}" prs_estimate \
    bash /app/pipeline/12_score_prs.sh "$case" "$label" || return 1
  # the PRS results are in data/results/...; its intermediate files are deleted
  # (the cleaned files in the work folder stay: step 1's skip and the 0/0 fill use them)
  echo "--- deleting the PRS intermediate files ($work/prs*)"
  docker run --rm "${user[@]}" -v "$ROOT/data:/app/data" prs_estimate sh -c "rm -rf /app/$work/prs /app/$work/prs_* /app/$work/pgsc /app/$work/pgsc_*"
}

ok=() failed=(); declare -A cleaned_redo=()
n_jobs=${#jobs[@]}; j=0
for line in "${jobs[@]}"; do
  j=$((j + 1))
  IFS=$'\t' read -r ln rest <<< "$line"
  read -r c p f a b d extra <<< "$rest"
  jl="job $j/$n_jobs (line $ln)"
  # 4th-6th columns, any order: METHODS (its names), THREADS (a number), LABEL (the rest)
  l="" jm="" jt="" bad=""
  for x in ${a:-} ${b:-} ${d:-}; do
    if [[ $x =~ $METHODS_RE ]]; then if [[ -z $jm ]]; then jm=$x; else bad=1; fi
    elif [[ $x =~ ^[0-9]+$ ]]; then if [[ -z $jt ]] && (( 10#$x >= 1 && 10#$x <= 256 )); then jt=$((10#$x)); else bad=1; fi
    elif [[ $x == *,* || $x =~ ^(FullAdj_|Unadjusted_|MidEastOnlyAdj_|PGSC_EMP) ]]; then bad=1   # a misspelled method list
    elif [[ -z $l ]]; then l=$x
    else bad=1; fi
  done
  if [[ -z ${f:-} || -n ${extra:-} || -n $bad ]]; then
    echo "ERROR: $jl needs 3 to 6 columns: CASE PRS_ID FILE [LABEL] [METHODS] [THREADS] (METHODS: names from --methods, comma-separated, no spaces; THREADS: 1-256)" >&2
    failed+=("$jl"); continue
  fi
  t=${l:-$(type_of "${f%%,*}")}
  if run_job "$jl" "$c" "$p" "$f" "$l" "$jm" "$jt"; then ok+=("$jl: $c $p ${t:-?}"); else failed+=("$jl: $c $p ${t:-?}"); echo "=== FAILED: $jl"; fi
done

echo; echo "=== finished: ${#ok[@]} ok, ${#failed[@]} failed"
for j in "${ok[@]}"; do echo "  ok      $j"; done
for j in "${failed[@]}"; do echo "  FAILED  $j"; done
[[ ${#failed[@]} -eq 0 ]]
