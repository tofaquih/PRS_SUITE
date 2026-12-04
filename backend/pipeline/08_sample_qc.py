#!/usr/bin/env python3
"""Sample QC of one input (step 5 of run_pipeline.sh). Removes nothing; sets flags
(Round 71: shown in prs_result.json, pgsc_result.json and the web page; with
QC_ACTION=stop a flag stops the run).

Genotypes (the cleaned VCF; counted by plink2, user decision, audit row 2):
  call rate       1 - F_MISS of plink2 --missing (.smiss), at the sites of the file
                  (reads/gVCF: the score and PCA sites; genotypes below MIN_DP/MIN_GQ
                  are missing)                     flag: missing rate > QC_MAX_MISSING
  heterozygosity  HET_SNP_CT / OBS_CT of plink2 --sample-counts (reported)
  allele balance  heterozygous calls with FORMAT/AD: ALT read fraction; share outside
                  0.25-0.75 (contamination, artefacts)    flag: > QC_MAX_HET_AB_OUTSIDE
  site depth      FORMAT/DP at the sites (reads/gVCF): median; flag: < QC_MIN_SITE_DEPTH
Sex (sample swaps; flagged only when EXPECTED_SEX is set and differs):
  VCF/PLINK/gVCF  chromosome X outside the PARs: heterozygous / (het + hom-ALT) SNV
                  calls; < 0.1 male, > 0.3 female (at least 50 calls)
  reads           X / autosome depth ratio from samtools idxstats: < 0.65 male, > 0.85 female
Reads (FASTQ, BAM/CRAM; from 02 and 03, --read-qc JSON files):
  mapped fraction  flag: < QC_MIN_MAPPED;  duplicate fraction  flag: > QC_MAX_DUPLICATES
  plus depth, base quality, error rate, properly paired (reported)
A variants-only file (one person, no 0/0) has a call rate of 1 and a heterozygosity of
its variant sites only: noted, and no missingness flag is made from it.

Usage: 08_sample_qc.py --out JSON --vcf CLEANED_VCF --format FMT --build BUILD
                       [--counts HARMONIZE_COUNTS_TSV] [--sex-vcf VCF] [--read-qc JSON ...]
Thresholds from the environment (config.sh).
"""
import argparse
import json
import os
import statistics
import subprocess
import sys
import tempfile

PAR = {"GRCh37": ((60001, 2699520), (154931044, 155260560)),
       "GRCh38": ((10001, 2781479), (155701383, 156030895))}


def env(k, d):
    return os.environ.get(k) or d


def table(path):
    rows = [l.rstrip("\n").split("\t") for l in open(path) if l.strip()]
    head = [h.lstrip("#") for h in rows[0]]
    return [dict(zip(head, r)) for r in rows[1:]]


def query(args):
    return subprocess.run(["bcftools", "query"] + args, check=True, capture_output=True, text=True).stdout


def allele_balance(vcf):
    hdr = subprocess.run(["bcftools", "view", "-h", vcf], check=True, capture_output=True, text=True).stdout
    if "##FORMAT=<ID=AD," not in hdr:
        return None
    fr = []
    for l in query(["-i", 'GT="het" && TYPE="snp"', "-f", "[%AD]\n", vcf]).splitlines():
        ad = [int(x) for x in l.split(",") if x.isdigit()]
        if len(ad) >= 2 and sum(ad[:2]) > 0:
            fr.append(ad[1] / sum(ad[:2]))
    if not fr:
        return {"heterozygous_calls_with_AD": 0}
    out = sum(1 for f in fr if f < 0.25 or f > 0.75)
    return {"heterozygous_calls_with_AD": len(fr), "median_alt_fraction": round(statistics.median(fr), 3),
            "fraction_outside_0.25_0.75": round(out / len(fr), 4)}


def site_depth(vcf):
    hdr = subprocess.run(["bcftools", "view", "-h", vcf], check=True, capture_output=True, text=True).stdout
    if "##FORMAT=<ID=DP," not in hdr:
        return None
    dp = [int(x) for x in query(["-f", "[%DP]\n", vcf]).split() if x.isdigit()]
    return {"sites_with_DP": len(dp), "median_DP": statistics.median(dp) if dp else None}


def sex_from_vcf(vcf, build):
    """X outside the PARs: het / (het + hom-ALT) SNV calls."""
    if not os.path.exists(vcf + ".tbi") and not os.path.exists(vcf + ".csi"):
        subprocess.run(["bcftools", "index", "-f", "-t", vcf], check=True, capture_output=True)
    present = subprocess.run(["bcftools", "index", "-s", vcf], capture_output=True, text=True).stdout.split()
    present = present[0::3] if present else []
    x = next((c for c in ("X", "chrX") if c in present), None)
    if not x:
        return {"method": "chromosome X calls", "x_calls": 0, "inferred": "unknown (no chromosome X in the file)"}
    (p1, p2) = PAR[build]
    gts = query(["-r", f"{x}:{p1[1] + 1}-{p2[0] - 1}", "-i", 'TYPE="snp"', "-f", "[%GT]\n", vcf]).split()
    het = sum(1 for g in gts if len(set(g.replace("|", "/").split("/")) - {"."}) == 2)
    hom = sum(1 for g in gts if g.replace("|", "/") in ("1/1", "2/2", "1", "2"))
    n = het + hom
    r = het / n if n else None
    inferred = "unknown (fewer than 50 calls)" if n < 50 else ("male" if r < 0.1 else "female" if r > 0.3 else "unclear")
    return {"method": "chromosome X outside the PARs: heterozygous / (het + hom-ALT) SNVs",
            "x_calls": n, "x_het_fraction": round(r, 4) if r is not None else None, "inferred": inferred}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--format", required=True)
    ap.add_argument("--build", required=True)
    ap.add_argument("--counts")
    ap.add_argument("--sex-vcf")
    ap.add_argument("--read-qc", nargs="*", default=[])
    a = ap.parse_args()
    max_missing = float(env("QC_MAX_MISSING", "0.05"))
    max_ab = float(env("QC_MAX_HET_AB_OUTSIDE", "0.2"))
    min_mapped = float(env("QC_MIN_MAPPED", "0.9"))
    max_dup = float(env("QC_MAX_DUPLICATES", "0.3"))
    min_depth = float(env("QC_MIN_SITE_DEPTH", env("MIN_DP", "10")))
    expected_sex = env("EXPECTED_SEX", "").lower()

    with tempfile.TemporaryDirectory() as t:
        r = subprocess.run(["plink2", "--vcf", a.vcf, "--vcf-allow-no-nonvar", "--allow-extra-chr",
                            "--missing", "--sample-counts", "--out", f"{t}/qc"], capture_output=True, text=True)
        if r.returncode:
            sys.exit("plink2 sample QC failed:\n" + r.stdout[-2000:] + r.stderr[-2000:])
        smiss, scount = table(f"{t}/qc.smiss"), {x["IID"]: x for x in table(f"{t}/qc.scount")}
    pr = subprocess.Popen(["bcftools", "view", "-H", "-i", 'GT="RR"', a.vcf], stdout=subprocess.PIPE, text=True)
    n_homref = 1 if pr.stdout.readline() else 0   # one 0/0 is enough
    pr.kill(); pr.wait()
    variants_only = len(smiss) == 1 and n_homref == 0
    flags, notes = [], []
    report = {"n_variants": int(smiss[0]["OBS_CT"]) + int(smiss[0]["MISSING_CT"]) if smiss else 0,
              "format": a.format, "counted_by": "plink2 --missing --sample-counts; bcftools",
              "thresholds": {"QC_MAX_MISSING": max_missing, "QC_MAX_HET_AB_OUTSIDE": max_ab,
                             "QC_MIN_MAPPED": min_mapped, "QC_MAX_DUPLICATES": max_dup,
                             "QC_MIN_SITE_DEPTH": min_depth, "EXPECTED_SEX": expected_sex or None,
                             "MIN_DP": env("MIN_DP", "10"), "MIN_GQ": env("MIN_GQ", "20"),
                             "VCF_REQUIRE_PASS": env("VCF_REQUIRE_PASS", "yes")},
              "max_missing_flag_threshold": max_missing, "samples": []}
    for m in smiss:
        obs, fmiss = int(m["OBS_CT"]), float(m["F_MISS"])
        high = fmiss > max_missing and not variants_only
        report["samples"].append({
            "sample": m["IID"],
            "call_rate": round(1 - fmiss, 4),
            "missing_rate": round(fmiss, 4),
            "heterozygosity": round(int(scount[m["IID"]]["HET_SNP_CT"]) / obs, 4) if obs else None,
            "flag_high_missingness": high,
        })
        if high:
            flags.append(f"missing genotypes {fmiss:.1%} > {max_missing:.0%} of the sites")
    if variants_only:
        notes.append("variants-only file (no 0/0): call rate and heterozygosity cover the person's variant "
                     "sites only and are not a quality measure")
    if a.counts and os.path.exists(a.counts):
        report["cleaning"] = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(a.counts) if "\t" in l}

    ab = allele_balance(a.vcf)
    if ab is not None:
        report["het_allele_balance"] = ab
        f = ab.get("fraction_outside_0.25_0.75")
        if f is not None and ab["heterozygous_calls_with_AD"] >= 50 and f > max_ab:
            flags.append(f"allele balance: {f:.1%} of heterozygous calls have an ALT read fraction outside "
                         f"0.25-0.75 (> {max_ab:.0%}): possible contamination")
    if a.format in ("fastq", "bam", "gvcf"):
        sd = site_depth(a.vcf)
        if sd:
            report["site_depth"] = sd
            if sd["median_DP"] is not None and sd["median_DP"] < min_depth:
                flags.append(f"median depth at the score and PCA sites {sd['median_DP']} < {min_depth:g}")

    reads = {}
    for f in a.read_qc:
        if os.path.exists(f):
            reads.update({k: v for k, v in json.load(open(f)).items() if v is not None and k != "source"})
    sex = None
    if reads:
        report["reads"] = reads
        if reads.get("mapped_fraction") is not None and reads["mapped_fraction"] < min_mapped:
            flags.append(f"mapped reads {reads['mapped_fraction']:.1%} < {min_mapped:.0%}")
        if reads.get("duplicate_fraction") is not None and reads["duplicate_fraction"] > max_dup:
            flags.append(f"duplicate reads {reads['duplicate_fraction']:.1%} > {max_dup:.0%}")
        xr = reads.get("x_autosome_depth_ratio")
        sex = {"method": "X / autosome read depth (samtools idxstats)", "x_autosome_depth_ratio": xr,
               "inferred": "unknown (no chromosome X reads counted)" if xr is None
               else ("male" if xr < 0.65 else "female" if xr > 0.85 else "unclear")}
    elif a.sex_vcf:
        sex = sex_from_vcf(a.sex_vcf, a.build)
    if sex:
        report["sex"] = sex
        if expected_sex and sex["inferred"] in ("male", "female") and sex["inferred"] != expected_sex:
            flags.append(f"inferred sex {sex['inferred']} differs from EXPECTED_SEX {expected_sex}: possible sample swap")

    report["flags"] = flags
    report["notes"] = notes
    report["passed"] = not flags
    json.dump(report, open(a.out, "w"), indent=2)
    for r in report["samples"]:   # the sample ID is not printed (it can be a name, Round 63)
        print(f"  sample QC: call rate {r['call_rate']}, heterozygosity {r['heterozygosity']}", file=sys.stderr)
    if sex:
        print(f"  sample QC: inferred sex {sex['inferred']}", file=sys.stderr)
    for f in flags:
        print(f"  sample QC FLAG: {f}", file=sys.stderr)


if __name__ == "__main__":
    main()
