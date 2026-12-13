#!/usr/bin/env python3
"""Write one case's results page as a single HTML file that opens without the web app
(Round 81, user: to share it). The page is index.html with the case's data built in
(the same data the app serves: /api/cases, /api/case/CASE, /api/refscores/...,
/api/pgscref/... for every run), so it stays interactive. Read-only for the results.

Usage (inside the container, results mounted at /app/data, web folder at /app/web):
    python3 /app/web/export_case_html.py CASE
Writes data/exports/CASE.html (RESULTS_ROOT/../exports/). The file holds the person's
genetic results: share it only with people who may see them.
"""
import json
import sys
from pathlib import Path

from fastapi import HTTPException

import app


def main(case):
    if case not in app.cases():
        sys.exit(f"no scored results for case {case} in {app.ROOT}")
    rows = app.case_runs(case)
    data = {"/api/cases": [case], f"/api/case/{case}": rows}
    for r in rows:
        for run, fn, api in ((r["ours_run"], app.refscores, "refscores"), (r["pgsc_run"], app.pgscref, "pgscref")):
            if not run:
                continue
            try:
                data[f"/api/{api}/{case}/{r['prs']}/{r['label']}/{run}"] = fn(case, r["prs"], r["label"], run)
            except HTTPException as e:   # the page shows it like the app's error
                print(f"note: {api} for {r['label']}/{run}: {e.detail}", file=sys.stderr)
    # "</" escaped so no text in the data can close the script element
    embed = json.dumps(data, separators=(",", ":")).replace("</", "<\\/")
    page = (app.HERE / "index.html").read_text()
    tag = "<script>"
    if page.count(tag) != 1:
        sys.exit("index.html: expected one <script> element")
    page = page.replace(tag, f"<script>window.PRS_EMBED = {embed};</script>\n{tag}", 1)
    out = app.ROOT.parent / "exports" / f"{case}.html"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(page)
    print(f"wrote {out}: {len(rows)} result row(s), {out.stat().st_size // 1024} KB")


if __name__ == "__main__":
    if len(sys.argv) != 2 or not app.NAME.match(sys.argv[1]):
        sys.exit("usage: export_case_html.py CASE")
    main(sys.argv[1])
