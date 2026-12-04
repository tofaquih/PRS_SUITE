"""Results viewer: a small web page that reads data/results/ and shows the PRS
results of a case as tiles, one tile per scored input/run, with the reference
distribution, the person's position and the band cutoffs.

Read-only: it never writes or runs anything.

Run (inside the container, results folder mounted at /app/data):
    uvicorn app:app --host 0.0.0.0 --port 8000 --app-dir /app/web
Setting: RESULTS_ROOT (default /app/data/results).

Folder layout it reads (written by the pipeline):
    RESULTS_ROOT/CASE/PRS_ID/LABEL/            input_info.json, coverage_report.json, prs_info.json, qc.json
    RESULTS_ROOT/CASE/PRS_ID/LABEL/RUN/        prs_result.json, reference_scores.tsv, score_file.tsv
"""
import csv
import json
import os
import re
from pathlib import Path

from fastapi import FastAPI, HTTPException
from fastapi.responses import FileResponse

ROOT = Path(os.environ.get("RESULTS_ROOT", "/app/data/results"))
HERE = Path(__file__).resolve().parent
NAME = re.compile(r"^[A-Za-z0-9_.-]+$")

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
        return json.load(open(p))
    except (OSError, ValueError):
        return None


@app.get("/")
def index():
    return FileResponse(HERE / "index.html")


@app.get("/api/cases")
def cases():
    """Cases with at least one scored run."""
    if not ROOT.is_dir():
        return []
    return [c for c in subdirs(ROOT) if any((ROOT / c).glob("*/*/*/prs_result.json"))]


@app.get("/api/case/{case}")
def case_runs(case: str):
    """Every scored run of a case, for every PRS: the run's prs_result.json plus
    the input's input_info and coverage report."""
    d = folder(case)
    out = []
    for prs in subdirs(d):
        for label in subdirs(d / prs):
            ld = d / prs / label
            info = {k: read_json(ld / f"{k}.json") for k in ("input_info", "coverage_report")}
            for run in subdirs(ld):
                res = read_json(ld / run / "prs_result.json")
                if res is not None:
                    out.append({"key": f"{case}/{prs}/{label}/{run}", "case": case, "prs": prs,
                                "label": label, "run": run, "result": res, **info})
    return out


@app.get("/api/refscores/{case}/{prs}/{label}/{run}")
def refscores(case: str, prs: str, label: str, run: str):
    """Reference people's adjusted scores, by tool and reference set."""
    f = folder(case, prs, label, run) / "reference_scores.tsv"
    if not f.is_file():
        raise HTTPException(404, "no reference_scores.tsv")
    out = {}
    with open(f) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            out.setdefault(r["tool"], {}).setdefault(r["set"], []).append(float(r["adjusted_score"]))
    return out
