#!/usr/bin/env python3
"""Count how many score variants are usable at each pipeline stage.

A score variant counts as present at a stage when the VCF has a record at the
same CHROM:POS with the same two alleles (REF/ALT in either order), and as
called when every sample also has a non-missing genotype there.

For a variants-only file (one person, no 0/0 at all, e.g. a WGS variant file)
"absent" mostly means "same as the reference (0/0)", not "not measured"; the
report says so in "note".

Usage: 11_score_variant_coverage_report.py OUT_PREFIX SCORE_VARIANTS_TSV LABEL=VCF [LABEL=VCF ...]
Writes OUT_PREFIX.json (summary) and OUT_PREFIX.per_variant.tsv
"""
import csv
import json
import subprocess
import sys


def load_vcf(path):
    """{(chrom, pos, frozenset(alleles)): all_samples_called}, number of samples,
    and whether any genotype is 0/0"""
    out, n_samples, any_homref = {}, 0, False
    proc = subprocess.Popen(["bcftools", "query", "-f", "%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n", path],
                            stdout=subprocess.PIPE, text=True)
    for line in proc.stdout:
        f = line.rstrip("\n").split("\t")
        key = (f[0].replace("chr", ""), f[1], frozenset((f[2].upper(), f[3].upper())))
        gts = [g.replace("|", "/").split("/") for g in f[4:]]
        n_samples = len(gts)
        called = all("." not in g for g in gts) if gts else False
        any_homref = any_homref or any(set(g) == {"0"} for g in gts)
        out[key] = out.get(key, False) or called
    proc.wait()
    if proc.returncode:
        sys.exit(f"bcftools failed on {path}")
    return out, n_samples, any_homref


def main(prefix, variants_tsv, stages):
    variants = list(csv.DictReader(open(variants_tsv), delimiter="\t"))
    stage_data, notes = [], []
    build = variants_tsv.split("score_variants.")[-1].split(".tsv")[0]
    for s in stages:
        label, path = s.split("=", 1)
        data, n_samples, any_homref = load_vcf(path)
        stage_data.append((label, data))
        if n_samples == 1 and not any_homref:
            notes.append(f"{label}: variants-only file (no 0/0 at all); 'absent' here mostly means "
                         "the person is 0/0 (same as the reference), not that the site was not measured")

    summary = {
        "score_variants_in_weight_file": len(variants),
        f"usable_in_{build}_reference": sum(v["status"] == "ok" for v in variants),
        "not_usable_by_reason": {},
        "ambiguous_AT_CG_among_usable": sum(v["status"] == "ok" and v["ambiguous"] == "yes" for v in variants),
        "stages": {},
    }
    for v in variants:
        if v["status"] != "ok":
            summary["not_usable_by_reason"][v["status"]] = summary["not_usable_by_reason"].get(v["status"], 0) + 1

    rows = []
    for v in variants:
        row = {k: v[k] for k in ("rsID", "chrom", "pos", "effect_allele", "other_allele",
                                 "effect_weight", "ref", "alt", "ambiguous", "status")}
        key = (v["chrom"], v["pos"], frozenset((v["ref"], v["alt"])))
        for label, data in stage_data:
            if v["status"] != "ok":
                row[label] = "not_usable"
            elif key not in data:
                row[label] = "absent"
            else:
                row[label] = "called" if data[key] else "present_missing_genotype"
        rows.append(row)

    for label, _ in stage_data:
        vals = [r[label] for r in rows]
        summary["stages"][label] = {
            "present": sum(x in ("called", "present_missing_genotype") for x in vals),
            "called": vals.count("called"),
            "absent": vals.count("absent"),
        }
    for label, s in summary["stages"].items():
        s["called_pct_of_weight_file"] = round(100 * s["called"] / len(variants), 2) if variants else 0

    summary["notes"] = notes
    json.dump(summary, open(prefix + ".json", "w"), indent=2)
    with open(prefix + ".per_variant.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    for label, s in summary["stages"].items():
        print(f"{label}: called {s['called']} / {len(variants)} ({s['called_pct_of_weight_file']}%)",
              file=sys.stderr)


if __name__ == "__main__":
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2], sys.argv[3:])
