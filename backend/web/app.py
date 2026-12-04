"""Results viewer: a small web page that reads data/results/ and shows the PRS
results of a case, one row/tile per scored input and run, for every method that
was run (METHODS, Round 74: FullAdj_Global, FullAdj_MiddleEast, Unadjusted_*,
MidEastOnlyAdj_MiddleEast, PGSC_EMP_NearestPop), with the variants used, left out
and filled. Results made before Round 74 are shown under the new method names.

Read-only: it never writes or runs anything.

Run (inside the container, results folder mounted at /app/data):
    uvicorn app:app --host 0.0.0.0 --port 8000 --app-dir /app/web
Setting: RESULTS_ROOT (default /app/data/results).

Folder layout it reads (written by the pipeline):
    RESULTS_ROOT/CASE/PRS_ID/LABEL/              input_info.json, coverage_report.json, prs_info.json, qc.json
    RESULTS_ROOT/CASE/PRS_ID/LABEL/prsSUFFIX/    ours: prs_result.json, reference_scores_by_method.tsv
    RESULTS_ROOT/CASE/PRS_ID/LABEL/pgscSUFFIX/   PGS Catalog: pgsc_result.json, pgsc_pgs.txt.gz,
                                                 pgsc_popsimilarity.txt.gz, pgsc_info.json.gz,
                                                 match_summary.csv, pgsc_scorefile.txt.gz, fill_pgsc.json
    SUFFIX ("", "_fill", "_nofill", plus "_TAG" with RUN_TAG) pairs a run of ours with
    the PGS Catalog run made with it.
"""
import csv
import gzip
import json
import os
import re
from pathlib import Path

from fastapi import FastAPI, HTTPException
from fastapi.responses import FileResponse

ROOT = Path(os.environ.get("RESULTS_ROOT", "/app/data/results"))
HERE = Path(__file__).resolve().parent
NAME = re.compile(r"^[A-Za-z0-9_.-]+$")
RUN = re.compile(r"^(prs|pgsc)((?:_[A-Za-z0-9.-]+)*)$")   # run folder -> method, suffix

app = FastAPI(title="PRS results")


def folder(*parts):
    """A folder under ROOT; every part must be a plain name (no '/', no '..')."""
    for p in parts:
        if not NAME.match(p) or p in (".", ".."):
            raise HTTPException(400, f"bad name: {p}")
    d = ROOT.joinpath(*parts)
    if not d.is_dir():
        raise HTTPException(404, "not found: " + "/".join(parts))
    return d


def subdirs(d):
    return sorted(x.name for x in d.iterdir() if x.is_dir() and NAME.match(x.name))


def read_json(p):
    try:
        opener = gzip.open if str(p).endswith(".gz") else open
        with opener(p, "rt") as fh:
            return json.load(fh)
    except (OSError, ValueError):
        return None


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


# results made before Round 74: (reference set, adjustment) -> method name. Before Round 63
# a result had one adjustment per set, "own" (no "adjustments"); ALL with its own fit is
# the same as FullAdj_Global (both fitted on ALL).
OLD_METHOD = {("ALL", "all"): "FullAdj_Global", ("MID", "all"): "FullAdj_MiddleEast",
              ("ALL", "none"): "Unadjusted_Global", ("MID", "none"): "Unadjusted_MiddleEast",
              ("MID", "own"): "MidEastOnlyAdj_MiddleEast", ("ALL", "own"): "FullAdj_Global"}
ORDER = ("all", "none", "own")   # ALL·all wins over ALL·own for FullAdj_Global


def upgrade(res):
    """prs_result.json made before Round 74 (tools -> sets -> adjustments) in the
    Round 74 form (tools -> methods; methods_reported)."""
    if not res or any("methods" in t for t in (res.get("tools") or {}).values()):
        return res
    names = []
    for tool, t in (res.get("tools") or {}).items():
        methods = {}
        for s, e in (t.get("sets") or {}).items():
            adjs = e.get("adjustments") or {"own": e}
            for adj in sorted(adjs, key=ORDER.index):
                m = OLD_METHOD.get((s, adj))
                if m and m not in methods:
                    methods[m] = {"ranked_among": s, "reference_people": e.get("reference_people"),
                                  "person_raw_score": adjs[adj].get("person_raw_score", e.get("person_raw_score")),
                                  **{k: v for k, v in adjs[adj].items() if k != "person_raw_score"}}
        t["methods"] = methods
        names = names or list(methods)
    res["methods_reported"] = names
    return res


def pgsc_summary(d):
    """The PGS Catalog run in folder d: the person's result and the variant counts
    (pgscatalog-match's summary: every usable weight-file row once)."""
    res = read_json(d / "pgsc_result.json")
    if res is None or not res.get("person"):
        return None
    p, sim = res["person"][0], (res.get("most_similar_population") or [{}])[0]
    counts = {"usable": 0, "used": 0, "not_in_person": 0, "not_in_reference": 0, "ambiguous_AT_CG": 0,
              "multiallelic": 0, "duplicate": 0, "excluded_other": 0, "ambiguous_AT_CG_used": 0}
    ms = d / "match_summary.csv"
    if ms.is_file():
        for r in csv.DictReader(open(ms)):
            if r.get("dataset") == "reference":
                continue
            n = int(float(r.get("count") or 0))
            counts["usable"] += n
            st, yes = r.get("match_status"), lambda k: r.get(k) == "true"
            if st == "matched":
                counts["used"] += n
                counts["ambiguous_AT_CG_used"] += n if yes("ambiguous") else 0
            elif st == "unmatched":
                counts["not_in_person"] += n
            elif yes("ambiguous"):
                counts["ambiguous_AT_CG"] += n
            elif yes("is_multiallelic"):
                counts["multiallelic"] += n
            elif yes("duplicate_best_match") or yes("duplicate_ID"):
                counts["duplicate"] += n
            elif r.get("match_IDs") == "false":
                counts["not_in_reference"] += n
            else:
                counts["excluded_other"] += n
    sf = d / "pgsc_scorefile.txt.gz"
    if sf.is_file():
        with gzip.open(sf, "rt") as fh:
            counts["in_scorefile"] = sum(1 for _ in fh) - 1
    fill = read_json(d / "fill_pgsc.json")
    pct = num(p.get("percentile_MostSimilarPop"))
    return {"z": num(p.get("Z_MostSimilarPop")), "percentile": pct, "raw_score": num(p.get("SUM")),
            "closest_population": sim.get("MostSimilarPop"),
            "low_confidence": str(sim.get("MostSimilarPop_LowConfidence")) == "True",
            "probabilities": {k[5:]: num(v) for k, v in sim.items() if k.startswith("RF_P_")},
            "plink2_equals_prsice2": p.get("plink2_equals_prsice2"),
            "coverage_weighted": p.get("coverage_weighted"), "coverage_weight": res.get("coverage_weight"),
            "counts": counts, "fill": fill}


@app.get("/")
def index():
    return FileResponse(HERE / "index.html")


@app.get("/api/cases")
def cases():
    """Cases with at least one scored run (ours or the PGS Catalog method)."""
    if not ROOT.is_dir():
        return []
    return [c for c in subdirs(ROOT)
            if any((ROOT / c).glob("*/*/*/prs_result.json")) or any((ROOT / c).glob("*/*/*/pgsc_result.json"))]


@app.get("/api/case/{case}")
def case_runs(case: str):
    """Every scored run of a case, for every PRS: ours (prs_result.json) and the PGS
    Catalog method's summary, paired by run suffix, plus the input's info, coverage and sample QC (qc.json, Round 71)."""
    d = folder(case)
    out = []
    for prs in subdirs(d):
        for label in subdirs(d / prs):
            ld = d / prs / label
            info = {k: read_json(ld / f"{k}.json") for k in ("input_info", "coverage_report", "qc")}
            runs = {}
            for run in subdirs(ld):
                m = RUN.match(run)
                if m:
                    runs.setdefault(m.group(2), {})[m.group(1)] = run
            for suffix, r in sorted(runs.items()):
                ours = upgrade(read_json(ld / r["prs"] / "prs_result.json")) if "prs" in r else None
                pgsc = pgsc_summary(ld / r["pgsc"]) if "pgsc" in r else None
                if ours is None and pgsc is None:
                    continue
                out.append({"key": f"{case}/{prs}/{label}/{suffix or '-'}", "case": case, "prs": prs, "label": label,
                            "suffix": suffix, "ours_run": r.get("prs") if ours else None,
                            "pgsc_run": r.get("pgsc") if pgsc else None,
                            "result": ours, "pgsc": pgsc, **info})
    return out


@app.get("/api/refscores/{case}/{prs}/{label}/{run}")
def refscores(case: str, prs: str, label: str, run: str):
    """Ours: the reference people's adjusted scores, by tool and method. Older results
    (by set and adjustment, before Round 74) come under the new method names."""
    d = folder(case, prs, label, run)
    out = {}
    f = d / "reference_scores_by_method.tsv"
    if f.is_file():
        with open(f) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                out.setdefault(r["tool"], {}).setdefault(r["method"], []).append(float(r["adjusted_score"]))
        return out
    f = d / "reference_scores_by_adjustment.tsv"
    if not f.is_file():
        f = d / "reference_scores.tsv"   # before Round 63: one adjustment per set, "own"
    if not f.is_file():
        raise HTTPException(404, "no reference scores")
    old = {}
    with open(f) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            old.setdefault(r["tool"], {}).setdefault((r["set"], r.get("adjustment", "own")), []) \
               .append(float(r["adjusted_score"]))
    for tool, by in old.items():
        for key in sorted(by, key=lambda k: ORDER.index(k[1])):
            m = OLD_METHOD.get(key)
            if m and m not in out.setdefault(tool, {}):
                out[tool][m] = by[key]
    return out


@app.get("/api/pgscref/{case}/{prs}/{label}/{run}")
def pgscref(case: str, prs: str, label: str, run: str):
    """PGS Catalog method: the reference distribution the person was ranked in: the
    unrelated reference people of the person's closest population, as z with that
    population's mean and SD (pgsc_info.json.gz, as Z_MostSimilarPop)."""
    d = folder(case, prs, label, run)
    s = pgsc_summary(d)
    info = read_json(d / "pgsc_info.json.gz")
    if s is None or info is None:
        raise HTTPException(404, "no PGS Catalog results")
    pop = s["closest_population"]
    dist = next(iter((info.get("pgs") or {}).get("dist_empirical", {}).values()), {}).get(pop)
    if not dist:
        raise HTTPException(404, f"no reference distribution for {pop}")
    keep = set()
    with gzip.open(d / "pgsc_popsimilarity.txt.gz", "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r.get("sampleset") == "reference" and r.get("SuperPop") == pop and r.get("Unrelated") == "True":
                keep.add(r["IID"])
    z = []
    with gzip.open(d / "pgsc_pgs.txt.gz", "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r.get("sampleset") == "reference" and r["IID"] in keep and num(r.get("SUM")) is not None:
                z.append((float(r["SUM"]) - dist["mean"]) / dist["std"])
    return {"population": pop, "z": z}
