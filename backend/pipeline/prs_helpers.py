#!/usr/bin/env python3
"""Small file steps used by 12_score_prs.sh and lib.sh.

  score_all VARIANTS_TSV OUT
      OUT/score_all.tsv       SNP A1 A2 BETA P for every usable weight-file variant
                              (SNP = CHROM:POS:REF:ALT, REF = the genome's base);
                              its SNP column = the IDs taken from the reference
      OUT/score_positions.txt CHROM POS POS  (for plink2 --extract range)
      OUT/score_windows.txt   reference records to take: SNPs at their exact
                              position; indels CHROM POS-250 POS+250, so an indel
                              written at another position before normalising is
                              still found
      OUT/score_sites.tsv     CHROM POS REF ALT (for filling 0/0)
  pca_sites OUT
      OUT/pca_sites.tsv (CHROM POS REF ALT) and .positions for the pruned PCA variants
  cache_key NAME=VALUE... -- FILE...   key of a cached step (lib.sh cache_key)
  read_qc OUT_JSON FASTA_FAI STATS... -- IDXSTATS...   read QC summary (03_call_genotypes_from_bam.sh)
Reference sets: plink2 --keep-if; score variant selection: pgscatalog-match; PCA
variants: pgscatalog-intersect (audit rows 1, 3, 4).
"""
import csv
import json
import os
import sys


def score_all(variants, out):
    with open(f"{out}/score_all.tsv", "w") as fh, open(f"{out}/score_positions.txt", "w") as pos, \
            open(f"{out}/score_sites.tsv", "w") as sites, open(f"{out}/score_windows.txt", "w") as win:
        fh.write("SNP\tA1\tA2\tBETA\tP\n")
        for v in csv.DictReader(open(variants), delimiter="\t"):
            if v["status"] != "ok":
                continue
            ea, a2 = (v["ref"], v["alt"]) if v["effect_is"] == "ref" else (v["alt"], v["ref"])
            fh.write(f"{v['chrom']}:{v['pos']}:{v['ref']}:{v['alt']}\t{ea}\t{a2}\t{v['effect_weight']}\t1\n")
            pos.write(f"{v['chrom']}\t{v['pos']}\t{v['pos']}\n")
            p = int(v["pos"])
            w = 0 if len(v["ref"]) == len(v["alt"]) == 1 else 250   # SNP: exact position
            win.write(f"{v['chrom']}\t{max(1, p - w)}\t{p + w}\n")
            sites.write(f"{v['chrom']}\t{v['pos']}\t{v['ref']}\t{v['alt']}\n")


def pvar_rows(out):
    for l in open(f"{out}/pca_ref.pvar"):
        if not l.startswith("#"):
            yield l.split()[:5]


def pca_sites(out):
    keep = {l.strip() for l in open(f"{out}/pca_prune.prune.in")}
    with open(f"{out}/pca_sites.tsv", "w") as s, open(f"{out}/pca_sites.positions", "w") as pos:
        for c, p, i, ref, alt in pvar_rows(out):
            if i in keep:
                s.write(f"{c}\t{p}\t{ref}\t{alt}\n")
                pos.write(f"{c}\t{p}\t{p}\n")


def cache_key(*args):
    """cache_key NAME=VALUE... -- FILE...: JSON with the settings and, per file, its path,
    size and modification time (a PLINK prefix: its .bed, .bim and .fam)."""
    if "--" not in args:
        sys.exit("cache_key: NAME=VALUE... -- FILE...")
    i = args.index("--")
    settings = dict(a.split("=", 1) for a in args[:i])
    files = []
    for f in args[i + 1:]:
        parts = [f] if os.path.exists(f) else [f + e for e in (".bed", ".bim", ".fam")]
        for p in parts:
            st = os.stat(p)   # a missing file stops here (it was checked before)
            files.append([p, st.st_size, st.st_mtime_ns])
    print(json.dumps({"settings": settings, "files": files}, sort_keys=True))


def read_qc(out_json, fai, *args):
    """read_qc OUT_JSON FASTA_FAI STATS... -- IDXSTATS...: one summary of samtools stats
    (one file per chromosome and input file, from the reads streamed to the caller) and
    samtools idxstats (one per input file)."""
    i = args.index("--") if "--" in args else len(args)
    stats, idx = args[:i], args[i + 1:]
    lens = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(fai)}
    sn = {}
    wq = {"error rate": 0.0, "average quality": 0.0}
    for f in stats:
        d = {}
        for l in open(f):
            if l.startswith("SN\t"):
                k, v = l.split("\t")[1:3]
                d[k.rstrip(":")] = float(v)
        for k in ("raw total sequences", "reads mapped", "reads duplicated", "reads MQ0",
                  "bases mapped (cigar)", "reads properly paired", "reads paired"):
            sn[k] = sn.get(k, 0) + d.get(k, 0)
        b = d.get("bases mapped (cigar)", 0)
        for k in wq:
            wq[k] += d.get(k, 0) * b
    bases = sn.get("bases mapped (cigar)", 0)
    auto = [c for c in lens if c.replace("chr", "").isdigit() and 1 <= int(c.replace("chr", "")) <= 22]
    auto_len = sum(lens[c] for c in auto)
    reads = sn.get("reads mapped", 0)
    out = {"source": "samtools stats on the reads of chromosomes 1-22 (as read for calling), samtools idxstats",
           "reads_on_autosomes": int(reads),
           "duplicate_fraction": round(sn.get("reads duplicated", 0) / reads, 4) if reads else None,
           "mapq0_fraction": round(sn.get("reads MQ0", 0) / reads, 4) if reads else None,
           "properly_paired_fraction": (round(sn["reads properly paired"] / sn["reads paired"], 4)
                                        if sn.get("reads paired") else None),
           "mean_depth_autosomes": round(bases / auto_len, 2) if auto_len else None,
           "error_rate": round(wq["error rate"] / bases, 5) if bases else None,
           "average_base_quality": round(wq["average quality"] / bases, 2) if bases else None}
    mapped = unmapped = 0
    per = {}
    for f in idx:
        for l in open(f):
            c, ln, m, u = l.rstrip("\n").split("\t")
            mapped += int(m); unmapped += int(u)
            per[c.replace("chr", "")] = per.get(c.replace("chr", ""), 0) + int(m)
    if idx and mapped + unmapped:
        out["mapped_fraction"] = round(mapped / (mapped + unmapped), 4)
        lx = next((lens[c] for c in lens if c.replace("chr", "") == "X"), None)
        a = sum(per.get(c.replace("chr", ""), 0) for c in auto)
        if lx and a:
            # reads per base on X / on the autosomes: ~0.5 male, ~1 female
            out["x_autosome_depth_ratio"] = round((per.get("X", 0) / lx) / (a / auto_len), 3)
            out["y_read_fraction"] = round(per.get("Y", 0) / a, 5)
    json.dump(out, open(out_json, "w"), indent=2)


if __name__ == "__main__":
    cmds = {"score_all": score_all, "pca_sites": pca_sites, "cache_key": cache_key, "read_qc": read_qc}
    if len(sys.argv) < 2 or sys.argv[1] not in cmds:
        sys.exit(__doc__)
    cmds[sys.argv[1]](*sys.argv[2:])
