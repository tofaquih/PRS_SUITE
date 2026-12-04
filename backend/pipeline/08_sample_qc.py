#!/usr/bin/env python3
"""Per-sample QC on the harmonized VCF, counted by plink2 (user decision, audit row 2).
Reports only; removes nothing.
  call rate       1 - F_MISS of plink2 --missing (.smiss)
  heterozygosity  HET_SNP_CT / OBS_CT of plink2 --sample-counts (.scount): heterozygous
                  SNP calls / non-missing calls. (plink2 --het needs allele frequencies
                  from more than one person, so it cannot be used for one person.)
The paper's missingness limit (5%) is used only to set a flag.
Usage: 08_sample_qc.py OUT_JSON VCF_GZ MAX_MISSING
"""
import json
import subprocess
import sys
import tempfile


def table(path):
    rows = [l.rstrip("\n").split("\t") for l in open(path) if l.strip()]
    head = [h.lstrip("#") for h in rows[0]]
    return [dict(zip(head, r)) for r in rows[1:]]


def main(out_json, vcf, max_missing):
    max_missing = float(max_missing)
    with tempfile.TemporaryDirectory() as t:
        r = subprocess.run(["plink2", "--vcf", vcf, "--vcf-allow-no-nonvar", "--allow-extra-chr",
                            "--missing", "--sample-counts", "--out", f"{t}/qc"], capture_output=True, text=True)
        if r.returncode:
            sys.exit("plink2 sample QC failed:\n" + r.stdout[-2000:] + r.stderr[-2000:])
        smiss, scount = table(f"{t}/qc.smiss"), {x["IID"]: x for x in table(f"{t}/qc.scount")}
    report = {"n_variants": int(smiss[0]["OBS_CT"]) + int(smiss[0]["MISSING_CT"]) if smiss else 0,
              "max_missing_flag_threshold": max_missing, "counted_by": "plink2 --missing --sample-counts",
              "samples": []}
    for m in smiss:
        obs, fmiss = int(m["OBS_CT"]), float(m["F_MISS"])
        report["samples"].append({
            "sample": m["IID"],
            "call_rate": round(1 - fmiss, 4),
            "missing_rate": round(fmiss, 4),
            "heterozygosity": round(int(scount[m["IID"]]["HET_SNP_CT"]) / obs, 4) if obs else None,
            "flag_high_missingness": fmiss > max_missing,
        })
    json.dump(report, open(out_json, "w"), indent=2)
    for r in report["samples"]:   # the sample ID is not printed (it can be a name, Round 63)
        print(f"  sample QC: call rate {r['call_rate']}, heterozygosity {r['heterozygosity']}"
              + (", HIGH MISSINGNESS" if r["flag_high_missingness"] else ""), file=sys.stderr)


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(*sys.argv[1:])
