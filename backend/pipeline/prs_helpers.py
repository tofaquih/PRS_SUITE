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
Reference sets: plink2 --keep-if; score variant selection: pgscatalog-match; PCA
variants: pgscatalog-intersect (audit rows 1, 3, 4).
"""
import csv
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


if __name__ == "__main__":
    cmds = {"score_all": score_all, "pca_sites": pca_sites}
    if len(sys.argv) < 2 or sys.argv[1] not in cmds:
        sys.exit(__doc__)
    cmds[sys.argv[1]](*sys.argv[2:])
