#!/usr/bin/env python3
"""Print every PRS result of a case side by side (terminal version of the web page).

Usage: compare_results.py CASE [PRS_ID]
  (in Docker: docker run --rm -v ~/prs_estimate/data:/app/data prs_estimate
              python3 /app/pipeline/compare_results.py case001)
Reads RESULTS_ROOT (default /app/data/results)/CASE/PRS_ID/LABEL/RUN/prs_result.json.
"""
import json
import os
import sys
from pathlib import Path

ROOT = Path(os.environ.get("RESULTS_ROOT", "/app/data/results"))


def main(case, prs=None):
    files = sorted((ROOT / case).glob(f"{prs or '*'}/*/*/prs_result.json"))
    if not files:
        sys.exit(f"no results for {case}{' / ' + prs if prs else ''} in {ROOT}")
    for prs_dir in sorted({f.parents[2] for f in files}):
        runs = [f for f in files if f.parents[2] == prs_dir]
        info = json.load(open(runs[0]))["prs"]
        print(f"\n{case} / {prs_dir.name}: {info.get('trait_reported', '')}  ({info.get('weight_file', '')})")
        for tool in ("plink2", "prsice2"):
            print(f"\n  {tool}")
            print(f"  {'input/run':22} {'method':26} {'variants':>8} {'raw score':>11} {'z':>6} {'pct z':>6} "
                  f"{'pct rank':>8} {'band z / rank':>22} {'W':>5} {'wt z':>6} {'wt rank':>7}")
            for f in runs:
                r = json.load(open(f))
                t = r["tools"][tool].get("methods")
                if t is None:
                    print(f"  {f.parents[1].name + '/' + f.parent.name:22} (made before Round 74: rerun it)")
                    continue
                for m in r["methods_reported"]:
                    x = t[m]
                    bands = f"{x['band_z']} / {x['band_rank']}" + (" !" if x["bands_disagree"] else "")
                    cw = x.get("coverage_weighted") or {}
                    w = (f"{cw['W']:>5.3f} {cw['z']:>+6.2f} {cw['percentile_rank']:>7.1f}" if cw else "")
                    print(f"  {f.parents[1].name + '/' + f.parent.name:22} {m:26} {r['variants']['used']:>8} "
                          f"{x['person_raw_score']:>11.3e} {x['z']:>+6.2f} {x['percentile_z']:>6.1f} "
                          f"{x['percentile_rank']:>8.1f} {bands:>22} {w}")
        print("\n  ! = z and rank give different bands; W = weight measured, wt = coverage-weighted")

if __name__ == "__main__":
    if len(sys.argv) not in (2, 3):
        sys.exit(__doc__)
    main(*sys.argv[1:])
