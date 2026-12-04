#!/usr/bin/env python3
"""Lift a weight file's positions to the other genome build.

Used only when there is no weight file for the data's build. The person's
genotypes are never lifted; only the score positions are.

Reads the weight file with the same column settings as prepare_score_sites.py
(COL_CHR, COL_POS, COL_EFFECT, COL_OTHER; PGS Catalog names by default), lifts
every position with CrossMap and the given chain, and writes a copy of the file
(tab-separated) with the chromosome/position columns replaced by the lifted
values. Variants that cannot be lifted get an empty position (prepare_score_sites.py
then marks them unusable). If a position maps to the opposite strand, the effect
allele, the other allele and hm_inferOtherAllele (if present) are reverse-complemented
so they stay correct on the new build's forward strand. An indel (an allele longer than
one base) there is not lifted (Round 71): its first (anchor) base and position would
change, which a position lift cannot give.

Usage: lift_weight_positions.py IN_WEIGHTS CHAIN TARGET_BUILD OUT_WEIGHTS
Writes OUT_WEIGHTS (gzip) and OUT_WEIGHTS.lift_counts.tsv
"""
import gzip
import re
import subprocess
import sys
import tempfile
from pathlib import Path

from prepare_score_sites import columns, read_table

COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def revcomp(x):
    """Reverse complement of each allele in x ("A", "AT", "A/T", "A,T")."""
    return re.sub(r"[ACGTacgt]+", lambda m: m.group(0).translate(COMP)[::-1], x)


def main(in_weights, chain, target_build, out_weights):
    meta, header, rows, _ = read_table(in_weights)
    col = columns(header)
    ci, pi = header.index(col["chr"]), header.index(col["pos"])
    flip_cols = [header.index(c) for c in (col["effect"], col["other"], "hm_inferOtherAllele") if c in header]

    with tempfile.TemporaryDirectory() as td:
        bed_in, bed_out = Path(td) / "in.bed", Path(td) / "out.bed"
        with open(bed_in, "w") as fh:
            for i, r in enumerate(rows):
                if len(r) > pi and r[pi].isdigit():
                    c = r[ci].replace("chr", "")
                    p = int(r[pi])
                    fh.write(f"{c}\t{p - 1}\t{p}\t{i}\t0\t+\n")
        subprocess.run(["CrossMap", "bed", chain, str(bed_in), str(bed_out)],
                       check=True, capture_output=True, text=True)
        lifted = {}
        for line in open(bed_out):
            f = line.rstrip("\n").split("\t")
            lifted[int(f[3])] = (f[0].replace("chr", ""), int(f[2]), f[5])

    n_lifted = n_flipped = n_indel_minus = 0
    allele_cols = [header.index(c) for c in (col["effect"], col["other"]) if c in header]
    for i, r in enumerate(rows):
        while len(r) < len(header):
            r.append("")
        if i in lifted and lifted[i][2] == "-" and any(len(r[k]) > 1 for k in allele_cols):
            r[pi] = ""                      # indel on the opposite strand: not lifted
            n_indel_minus += 1
        elif i in lifted:
            c, p, strand = lifted[i]
            r[ci], r[pi] = c, str(p)
            n_lifted += 1
            if strand == "-":
                for k in flip_cols:
                    r[k] = revcomp(r[k])
                n_flipped += 1
        else:
            r[pi] = ""

    with gzip.open(out_weights, "wt") as fh:
        for k, v in meta.items():
            if k == "HmPOS_build":
                v = target_build
            fh.write(f"#{k}={v}\n")
        fh.write(f"#lifted_from={Path(in_weights).name}\n")
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
    with open(str(out_weights) + ".lift_counts.tsv", "w") as fh:
        fh.write(f"variants\t{len(rows)}\nlifted\t{n_lifted}\nnot_lifted\t{len(rows) - n_lifted}\n"
                 f"strand_flipped\t{n_flipped}\nindel_on_opposite_strand_not_lifted\t{n_indel_minus}\n")
    print(f"lifted {n_lifted} of {len(rows)} weight positions to {target_build} "
          f"({n_flipped} on the opposite strand)", file=sys.stderr)


if __name__ == "__main__":
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    main(*sys.argv[1:])
