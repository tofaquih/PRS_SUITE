#!/usr/bin/env python3
"""Add 0/0 genotypes at given sites that are missing from a single-person
variants-only VCF (a VCF with no 0/0 at all, e.g. a WGS or exome variant file).

A site gets 0/0 only when NEITHER the cleaned VCF NOR the person's ORIGINAL
input has any record at that position. A position the original file has but
cleaning removed (e.g. REF not matching the genome, A/T or C/G, other
chromosomes) is NOT filled: the person may carry a variant there, so it stays
missing and is left out of the score. Positions where the cleaned VCF has a
record with other alleles are not filled either.
With CAPTURE_BED (exome input): sites outside the capture regions are not filled.

Usage: fill_hom_ref.py IN_VCF_GZ SITES_TSV OUT_VCF_GZ COUNTS_JSON [ORIGINAL_VCF_GZ [CAPTURE_BED]]
  IN_VCF_GZ   the cleaned VCF, sorted and indexed (records are copied to OUT)
  SITES_TSV   CHROM POS REF ALT (no header; chromosome with or without "chr";
              REF must be the genome's base)
  ORIGINAL_VCF_GZ  the person's input before cleaning (positions only)
  CAPTURE_BED      capture regions, chromosome names as IN_VCF_GZ (bcftools view -T)
"""
import json
import os
import subprocess
import sys
import tempfile


def positions(vcf, sites):
    """{(chrom without chr, pos)} of records in VCF at the given site positions,
    and the VCF's chromosome prefix ("chr" or "")."""
    # the prefix from the first record, or from the header's contig lines when the
    # file holds no records
    pr = subprocess.Popen(["bcftools", "view", "-H", vcf], stdout=subprocess.PIPE, text=True)
    first = pr.stdout.readline()
    pr.kill(); pr.wait()
    if not first:
        head = subprocess.run(["bcftools", "view", "-h", vcf], check=True, capture_output=True, text=True).stdout
        first = next((l[len("##contig=<ID="):] for l in head.splitlines() if l.startswith("##contig=<ID=")), "")
    prefix = "chr" if first.startswith("chr") else ""
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as t:
        for c, p in sites:
            t.write(f"{prefix}{c}\t{p}\n")
    out = subprocess.run(["bcftools", "query", "-T", t.name, "-f", "%CHROM\t%POS\n", vcf],
                         check=True, capture_output=True, text=True).stdout
    os.unlink(t.name)
    found = set()
    for l in out.splitlines():
        c, p = l.split("\t")
        found.add((c.replace("chr", ""), p))
    return found, prefix


def main(in_vcf, sites_tsv, out_vcf, counts_json, original_vcf=None, capture_bed=None):
    sites, seen = [], set()
    for l in open(sites_tsv):
        c, p, ref, alt = l.split()[:4]
        c = c.replace("chr", "")
        if (c, p, ref, alt) in seen:   # one 0/0 record per variant: a SNP and an indel at
            continue                   # one position are two score variants (Round 62)
        seen.add((c, p, ref, alt))
        sites.append((c, p, ref, alt))
    positions_only = [(c, p) for c, p, _, _ in sites]
    in_clean, prefix = positions(in_vcf, positions_only)
    in_orig = positions(original_vcf, positions_only)[0] if original_vcf else set()

    fills, n_clean, n_removed = [], 0, 0
    for c, p, ref, alt in sites:
        if (c, p) in in_clean:
            n_clean += 1
        elif (c, p) in in_orig:
            n_removed += 1      # the person has a record here, but cleaning removed it
        else:
            fills.append((c, p, ref, alt))

    header = subprocess.run(["bcftools", "view", "-h", in_vcf],
                            check=True, capture_output=True, text=True).stdout
    tmp = out_vcf + ".fills.vcf"
    with open(tmp, "w") as fh:
        fh.write(header)
        for c, p, ref, alt in fills:
            fh.write(f"{prefix}{c}\t{p}\t.\t{ref}\t{alt}\t.\t.\t.\tGT\t0/0\n")
    def run(*cmd):   # on failure: the tool's own message, then stop (Round 79)
        r = subprocess.run(list(cmd), capture_output=True, text=True)
        if r.returncode:
            sys.exit(f"{cmd[0]} {cmd[1]} failed:\n{r.stderr.strip()[-2000:]}")
    run("bcftools", "sort", "-Oz", "-o", f"{tmp}.gz", tmp)
    run("bcftools", "index", "-f", "-t", f"{tmp}.gz")
    n_filled, n_outside = len(fills), 0
    if capture_bed:   # keep only the fills inside the capture regions
        run("bcftools", "view", "-T", capture_bed, f"{tmp}.gz", "-Oz", "-o", f"{tmp}.cap.gz")
        os.replace(f"{tmp}.cap.gz", f"{tmp}.gz")
        run("bcftools", "index", "-f", "-t", f"{tmp}.gz")
        kept = int(subprocess.run(["bcftools", "index", "-n", f"{tmp}.gz"], check=True,
                                  capture_output=True, text=True).stdout.strip() or 0)
        n_filled, n_outside = kept, len(fills) - kept
    # both inputs are sorted and indexed: concat -a writes them merged in position order
    run("bcftools", "concat", "-a", in_vcf, f"{tmp}.gz", "-Oz", "-o", out_vcf)
    run("bcftools", "index", "-f", "-t", out_vcf)
    for f in (tmp, tmp + ".gz", tmp + ".gz.tbi"):
        if os.path.exists(f):
            os.unlink(f)
    counts = {"sites_checked": len(sites), "in_cleaned_vcf": n_clean,
              "in_original_but_removed_by_cleaning_not_filled": n_removed,
              "filled_0/0": n_filled}
    if capture_bed:
        counts["outside_capture_not_filled"] = n_outside
    json.dump(counts, open(counts_json, "w"), indent=2)
    print(f"  0/0 fill: {counts['sites_checked']} sites: {n_clean} already in the file, {n_filled} filled 0/0, "
          f"{n_removed} left missing (removed by cleaning)"
          + (f", {n_outside} outside the capture regions not filled" if capture_bed else ""), file=sys.stderr)


if __name__ == "__main__":
    if len(sys.argv) not in (5, 6, 7):
        sys.exit(__doc__)
    main(*sys.argv[1:])
