#!/usr/bin/env python3
"""Identify the format and genome build of uploaded genetic files.

Format: from the file name (FASTQ, BAM/CRAM, VCF/BCF, PLINK .bed/.bim/.fam).
Build:
  BAM/CRAM  contig lengths in the header, compared with each FASTA's .fai
            (and with the known GRCh37/GRCh38 chromosome 1 lengths)
  VCF       the same, using ##contig lines; if there are none or they do not
            decide it, REF alleles are checked against the FASTA(s)
  PLINK     alleles in the .bim are checked against the FASTA(s). Needs >= 90%
            match, so an array file on mixed strands will stop with an error
            showing the match rate rather than be guessed.
  FASTQ     not applicable; reads are aligned to the build set in FASTQ_ALIGN_BUILD
Stops with an error if the build cannot be determined. It never guesses.
If the environment variable INPUT_BUILD is set (GRCh37 or GRCh38), that build
is used instead; the automatic result is still recorded, with a warning if the
two disagree. Ignored for FASTQ (see FASTQ_ALIGN_BUILD).

Usage: 01_identify_input_format_and_genome_build.py OUT_JSON FASTA37 FASTA38 FILE [FILE ...]
Writes OUT_JSON: {"format": ..., "build": ..., "files": [...], "evidence": ...}
"""
import gzip
import json
import os
import random
import subprocess
import sys
import tempfile

CHR1_LEN = {249250621: "GRCh37", 248956422: "GRCh38"}
N_CHECK = 500


def build_from_contigs(contigs, fasta37, fasta38, evidence):
    """contigs: {name: length}. A build matches when every contig that the
    FASTA also has (names compared without "chr") has the same length, and
    at least one main chromosome is shared."""
    found = []
    for build, fasta in (("GRCh37", fasta37), ("GRCh38", fasta38)):
        if not fasta or not os.path.exists(fasta + ".fai"):
            continue
        fai = {l.split("\t")[0].replace("chr", ""): int(l.split("\t")[1]) for l in open(fasta + ".fai")}
        shared = [c for c in contigs if c.replace("chr", "") in fai]
        if shared and all(fai[c.replace("chr", "")] == contigs[c] for c in shared):
            found.append(build)
        evidence[f"contigs_shared_with_{build}_fasta"] = len(shared)
    for length, build in CHR1_LEN.items():
        if contigs.get("1", contigs.get("chr1")) == length:
            found.append(build)
    found = set(found)
    return found.pop() if len(found) == 1 else None


def fmt_of(path):
    p = path.lower()
    if p.endswith((".fastq", ".fq", ".fastq.gz", ".fq.gz")):
        return "fastq"
    if p.endswith((".bam", ".cram")):
        return "bam"
    if p.endswith((".vcf", ".vcf.gz", ".vcf.bgz", ".bcf")):
        return "vcf"
    if p.endswith((".bed", ".bim", ".fam")):
        return "plink"
    return None


def run(cmd):
    return subprocess.run(cmd, check=True, capture_output=True, text=True).stdout


def ref_match_rate(fasta, sites):
    """sites: list of (chrom, pos, a1, a2), A/T and C/G left out. Fraction where the
    FASTA base equals either allele, counted by bcftools +fixref (user decision, audit
    row 5): its "ref match" plus "swapped" (array-derived files often have REF/ALT
    swapped), out of all sites. Strand flips are NOT counted: a SNP's two alleles
    plus their complements cover all four bases, so that test would always pass."""
    if not fasta or not os.path.exists(fasta + ".fai"):
        return None
    # FASTA names keyed without "chr", so data "1" matches FASTA "chr1" and vice versa
    fai = {l.split("\t")[0].replace("chr", ""): l.split("\t")[0] for l in open(fasta + ".fai")}
    sites = sorted({s for s in sites if s[0] in fai}, key=lambda s: (fai[s[0]], s[1]))
    if not sites:
        return None   # nothing could be compared: "not tested", not a 0% match
    with tempfile.NamedTemporaryFile("w", suffix=".vcf", delete=False) as t:
        t.write("##fileformat=VCFv4.2\n" + "".join(f"##contig=<ID={fai[c]}>\n" for c in sorted({s[0] for s in sites})))
        t.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for c, p, a1, a2 in sites:
            t.write(f"{fai[c]}\t{p}\t.\t{a1}\t{a2}\t.\t.\t.\n")
    r = subprocess.run(["bcftools", "+fixref", t.name, "-Ou", "-o", os.devnull, "--", "-f", fasta, "-m", "flip"],
                       capture_output=True, text=True)
    os.unlink(t.name)
    ns = {}
    for l in (r.stdout + r.stderr).splitlines():
        f = l.split("\t")
        if f[0] == "NS" and len(f) > 2:
            ns[f[1].strip()] = int(f[2])
    if r.returncode or not ns.get("total"):
        sys.exit("bcftools +fixref failed:\n" + r.stderr[-2000:])
    return (ns["ref match"] + ns["swapped"]) / ns["total"]


def build_from_fasta(sites, fasta37, fasta38, evidence):
    r37 = ref_match_rate(fasta37, sites)
    r38 = ref_match_rate(fasta38, sites)
    evidence["checked_sites"] = len(sites)
    evidence["match_rate_GRCh37"] = r37
    evidence["match_rate_GRCh38"] = r38
    if r37 is not None and r37 >= 0.9:
        return "GRCh37"
    if r38 is not None and r38 >= 0.9:
        return "GRCh38"
    return None


def snv_sites_vcf(path):
    """N_CHECK SNVs picked at random (reservoir sampling while the file streams by, so a
    whole-genome VCF is never held in memory, Round 71). One ALT base per record; a
    gVCF's <NON_REF> / <*> ALT is ignored, so GATK records (G,<NON_REF>) count too.
    A/T and C/G sites are skipped (strand cannot be told from the alleles)."""
    rng = random.Random(1)
    pick, seen = [], 0
    proc = subprocess.Popen(["bcftools", "query", "-i", 'TYPE="snp"', "-f", "%CHROM\t%POS\t%REF\t%ALT\n", path],
                            stdout=subprocess.PIPE, text=True)
    for l in proc.stdout:
        c, p, ref, alt = l.rstrip("\n").split("\t")
        alts = [a for a in alt.upper().split(",") if a in ("A", "C", "G", "T")]
        ref = ref.upper()
        if len(ref) != 1 or len(alts) != 1 or {ref, alts[0]} in ({"A", "T"}, {"C", "G"}):
            continue
        site = (c.replace("chr", ""), int(p), ref, alts[0])
        seen += 1
        if len(pick) < N_CHECK:
            pick.append(site)
        else:
            j = rng.randrange(seen)
            if j < N_CHECK:
                pick[j] = site
    if proc.wait():
        sys.exit(f"bcftools could not read {path}")
    return pick


def snv_sites_bim(path):
    lines = [l.split() for l in open(path)]
    # A/T and C/G sites are skipped (strand cannot be told from the alleles)
    lines = [l for l in lines if len(l[4]) == 1 and len(l[5]) == 1 and l[4] in "ACGT" and l[5] in "ACGT"
             and {l[4], l[5]} not in ({"A", "T"}, {"C", "G"})]
    random.seed(1)
    pick = random.sample(lines, min(N_CHECK, len(lines)))
    return [(l[0].replace("chr", ""), int(l[3]), l[4].upper(), l[5].upper()) for l in pick]


def main(out_json, fasta37, fasta38, files):
    formats = {fmt_of(f) for f in files}
    if None in formats:
        sys.exit("unrecognised file type in: " + ", ".join(files))
    if len(formats) != 1:
        sys.exit("upload one input type at a time; got: " + ", ".join(sorted(formats)))
    fmt = formats.pop()
    for f in files:
        if not os.path.exists(f):
            sys.exit(f"file not found: {f}")
    evidence, build = {}, None

    if fmt == "fastq":
        build = "not_applicable"
    elif fmt == "bam":
        builds = set()
        for f in files:
            contigs = {}
            for l in run(["samtools", "view", "-H", f]).splitlines():
                if l.startswith("@SQ"):
                    tags = dict(t.split(":", 1) for t in l.split("\t")[1:] if ":" in t)
                    contigs[tags["SN"]] = int(tags["LN"])
            ev = {}
            builds.add(build_from_contigs(contigs, fasta37, fasta38, ev))
            evidence[f] = ev
        build = builds.pop() if len(builds) == 1 else None
    elif fmt == "vcf":
        builds = set()
        for f in files:
            contigs = {}
            for l in run(["bcftools", "view", "-h", f]).splitlines():
                if l.startswith("##contig=<"):
                    kv = dict(x.split("=", 1) for x in l[10:-1].split(",") if "=" in x)
                    if "ID" in kv and kv.get("length", "").isdigit():
                        contigs[kv["ID"]] = int(kv["length"])
            ev = {"contigs_in_header": len(contigs)}
            b = build_from_contigs(contigs, fasta37, fasta38, ev) if contigs else None
            evidence[f] = ev
            if b is None:
                ev = {}
                b = build_from_fasta(snv_sites_vcf(f), fasta37, fasta38, ev)
                evidence[f] = ev
            builds.add(b)
        build = builds.pop() if len(builds) == 1 else None
    elif fmt == "plink":
        prefixes = sorted({f.rsplit(".", 1)[0] for f in files})
        for p in prefixes:
            for ext in (".bed", ".bim", ".fam"):
                if not os.path.exists(p + ext):
                    sys.exit(f"PLINK set incomplete, missing {p + ext}")
        builds = set()
        for p in prefixes:
            ev = {}
            builds.add(build_from_fasta(snv_sites_bim(p + ".bim"), fasta37, fasta38, ev))
            evidence[p] = ev
        build = builds.pop() if len(builds) == 1 else None
        files = prefixes

    detected = build
    user_build = os.environ.get("INPUT_BUILD", "").strip()
    build_source = "detected"
    if user_build and fmt != "fastq":
        if user_build not in ("GRCh37", "GRCh38"):
            sys.exit(f"INPUT_BUILD must be GRCh37 or GRCh38, got '{user_build}'")
        build, build_source = user_build, "set by user (INPUT_BUILD)"
        if detected is None:
            print(f"WARNING: build set by user to {user_build}; automatic check could not "
                  f"determine it (see {out_json})", file=sys.stderr)
        elif detected != user_build:
            print(f"WARNING: build set by user to {user_build}, but the automatic check "
                  f"says {detected} (see {out_json})", file=sys.stderr)
    info = {"format": fmt, "build": build, "build_source": build_source,
            "build_detected": detected, "files": files, "evidence": evidence}
    json.dump(info, open(out_json, "w"), indent=2)
    if build is None:
        sys.exit("could not determine the genome build (see " + out_json + "); "
                 "if you know it, set INPUT_BUILD=GRCh37 or GRCh38")
    print(f"{fmt}\t{build}")


if __name__ == "__main__":
    if len(sys.argv) < 5:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:])
