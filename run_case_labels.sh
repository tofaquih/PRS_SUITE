#!/usr/bin/env bash
# Run one case from scratch on the HOST (WSL): delete the case's old results and
# work files, then for every input: clean it (run_pipeline.sh) and score it
# (12_score_prs.sh). Variants-only inputs are scored twice: with and without the 0/0 fill.
#
# Usage (from ~/prs_estimate):
#   bash run_case_labels.sh CASE PRS_ID LABEL=FILE [LABEL=FILE ...]
# Example:
#   bash run_case_labels.sh case001 PGS003866 bed=person.bed vcf=person.vcf.gz
# FILE is a file name inside data/uploads/CASE/. Extra settings for every run
# can be passed as environment variables listed in EXTRA_ENV, e.g.
#   EXTRA_ENV="-e COL_CHR=CHR -e COL_POS=BP" bash run_case_labels.sh ...
set -euo pipefail
[[ $# -ge 3 ]] || { sed -n '2,13p' "$0"; exit 1; }
CASE=$1; PRS=$2; shift 2
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
M=(-v "$ROOT/reference:/app/reference" -v "$ROOT/data:/app/data" -v "$ROOT/logs:/app/logs")
EXTRA=(${EXTRA_ENV:-})

for pair in "$@"; do
  f=${pair#*=}
  [[ -s "$ROOT/data/uploads/$CASE/$f" ]] || { echo "missing: data/uploads/$CASE/$f"; exit 1; }
done

# containers are kept after each run; stop if one of the names is already taken
names=()
for pair in "$@"; do l=${pair%%=*}; names+=("${CASE}_${l}" "${CASE}_${l}_prs" "${CASE}_${l}_prs_nofill"); done
taken=$(for n in "${names[@]}"; do docker ps -a --format '{{.Names}}' | grep -qx "$n" && echo "$n"; done || true)
if [[ -n $taken ]]; then
  echo "these containers already exist; remove them first (docker rm NAME) or keep them and use another case name:"
  echo "$taken"; exit 1
fi

echo "== deleting old results and work files of $CASE"
# through Docker: the files were written by Docker (root), so a plain rm would need sudo
docker run --rm -v "$ROOT/data:/app/data" prs_estimate rm -rf "/app/data/results/$CASE" "/app/data/work/$CASE"

run() {   # run CONTAINER_NAME [docker options] IMAGE COMMAND...
  local name=$1; shift
  docker run --name "$name" "${M[@]}" -e PRS_ID="$PRS" "${EXTRA[@]}" "$@"
}

for pair in "$@"; do
  label=${pair%%=*}; f=${pair#*=}
  echo; echo "== $CASE / $PRS / $label: cleaning $f"
  run "${CASE}_${label}" prs_estimate bash /app/pipeline/run_pipeline.sh "$CASE" "$label" "/app/data/uploads/$CASE/$f"
  echo; echo "== $CASE / $PRS / $label: PRS"
  run "${CASE}_${label}_prs" prs_estimate bash /app/pipeline/12_score_prs.sh "$CASE" "$label"
  if [[ -d "$ROOT/data/results/$CASE/$PRS/$label/prs_fill" ]]; then
    echo; echo "== $CASE / $PRS / $label: PRS without the 0/0 fill"
    run "${CASE}_${label}_prs_nofill" -e FILL_HOM_REF=no prs_estimate bash /app/pipeline/12_score_prs.sh "$CASE" "$label"
  fi
done

echo; echo "== done. Results:"
find "$ROOT/data/results/$CASE" -name prs_result.json | sort
