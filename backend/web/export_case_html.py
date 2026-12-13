#!/usr/bin/env python3
"""Write the results page as a single HTML file that opens without the web app
(Round 81, user: to share it). The page is index.html with the cases' data built in
(the same data the app serves: /api/cases, /api/case/CASE, /api/refscores/...,
/api/pgscref/... for every run), so it stays interactive, with the case list.
Read-only for the results.

Usage (inside the container, results mounted at /app/data, web folder at /app/web):
    python3 /app/web/export_case_html.py              every case -> data/exports/all_cases.html
    python3 /app/web/export_case_html.py CASE [CASE ...]   these  -> data/exports/CASE_CASE.html
(data/exports = RESULTS_ROOT/../exports/). The file holds the people's genetic results:
share it only with people who may see them.
"""
import json
import sys
from pathlib import Path

from fastapi import HTTPException

import app


def main(chosen):
    have = app.cases()
    for c in chosen:
        if c not in have:
            sys.exit(f"no scored results for case {c} in {app.ROOT}")
    cases = chosen or have
    if not cases:
        sys.exit(f"no scored results in {app.ROOT}")
    data = {"/api/cases": cases}
    n_rows = 0
    for case in cases:
        rows = app.case_runs(case)
        n_rows += len(rows)
        data[f"/api/case/{case}"] = rows
        add_refs(data, case, rows)
    write(data, f"{'_'.join(chosen)}.html" if chosen else "all_cases.html", cases, n_rows)


def add_refs(data, case, rows):
    for r in rows:
        for run, fn, api in ((r["ours_run"], app.refscores, "refscores"), (r["pgsc_run"], app.pgscref, "pgscref")):
            if not run:
                continue
            try:
                data[f"/api/{api}/{case}/{r['prs']}/{r['label']}/{run}"] = fn(case, r["prs"], r["label"], run)
            except HTTPException as e:   # the page shows it like the app's error
                print(f"note: {api} for {case}/{r['label']}/{run}: {e.detail}", file=sys.stderr)


def write(data, name, cases, n_rows):
    # "</" escaped so no text in the data can close the script element
    embed = json.dumps(data, separators=(",", ":")).replace("</", "<\\/")
    page = (app.HERE / "index.html").read_text()
    tag = "<script>"
    if page.count(tag) != 1:
        sys.exit("index.html: expected one <script> element")
    page = page.replace(tag, f"<script>window.PRS_EMBED = {embed};</script>\n{tag}", 1)
    out = app.ROOT.parent / "exports" / name
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(page)
    print(f"wrote {out}: {len(cases)} case(s), {n_rows} result row(s), {out.stat().st_size // 1024} KB")


if __name__ == "__main__":
    if any(not app.NAME.match(c) for c in sys.argv[1:]):
        sys.exit("usage: export_case_html.py [CASE ...] (no CASE: every case)")
    main(list(dict.fromkeys(sys.argv[1:])))
