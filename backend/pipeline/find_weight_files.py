#!/usr/bin/env python3
"""Find the weight file(s) of a PRS by name.

Every file in WEIGHTS_DIR whose name contains PRS_ID as a whole word is a candidate:
not next to another letter or digit (Round 71: PGS00386 does not take PGS003866_...;
TOY000001 takes TOY000001_hmPOS_GRCh37.txt.gz). Its genome
build is read from the file name: "GRCh37" or "GRCh38" in it. Both the ID and
the build are matched ignoring upper/lower case. Index and checksum files (.md5, .tbi, .csi) are skipped. Stops when no
file is found, when a candidate has no build (or both) in its name, or when a
build has more than one file, listing what it found.

Usage: find_weight_files.py WEIGHTS_DIR PRS_ID OUT_JSON
Writes OUT_JSON: {"GRCh37": path or null, "GRCh38": path or null}
"""
import json
import re
import sys
from pathlib import Path


def main(wdir, prs_id, out_json):
    d = Path(wdir)
    if not d.is_dir():
        sys.exit(f"weights folder not found: {wdir}")
    word = re.compile(rf"(?<![A-Za-z0-9]){re.escape(prs_id)}(?![A-Za-z0-9])", re.I)
    cands = sorted(f for f in d.iterdir()
                   if f.is_file() and word.search(f.name) and not f.name.endswith((".md5", ".tbi", ".csi")))
    if not cands:
        sys.exit(f"no weight file with '{prs_id}' in its name in {wdir}")
    found, problems = {"GRCh37": [], "GRCh38": []}, []
    for f in cands:
        builds = [b for b in found if b.lower() in f.name.lower()]
        if len(builds) != 1:
            problems.append(f"{f.name}: the name must contain exactly one of GRCh37 / GRCh38")
        else:
            found[builds[0]].append(f)
    for b, fs in found.items():
        if len(fs) > 1:
            problems.append(f"{b}: more than one file matches '{prs_id}': " + ", ".join(x.name for x in fs))
    if problems:
        sys.exit("weight files for '" + prs_id + "' in " + wdir + ":\n  " + "\n  ".join(problems))
    res = {b: (str(fs[0]) if fs else None) for b, fs in found.items()}
    json.dump(res, open(out_json, "w"), indent=2)
    print("weight files: " + ", ".join(f"{b}={Path(p).name if p else 'none'}" for b, p in res.items()),
          file=sys.stderr)


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(*sys.argv[1:])
