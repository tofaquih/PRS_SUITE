#!/usr/bin/env python3
"""Read a weight file with PGS Catalog's own tool (pgscatalog-format) and write the
score-site files the pipeline uses (Round 54, user decision: established tools).

1. The weight file is formatted by pgscatalog-format (PGS Catalog's reader: header,
   harmonised hm_chr/hm_pos, effect type, duplicates). A file that is not in PGS
   Catalog format (columns named with COL_CHR, COL_POS, COL_EFFECT, COL_OTHER,
   COL_WEIGHT) is first copied into PGS Catalog's column names; a lifted file
   (lift_weight_positions.py) gets HmPOS_build = this build in its header.
2. The variants it writes are used for two jobs, kept apart:
   - matching to the person: done later by pgscatalog-match (12_score_prs.sh), on
     scorefile_match.<build>.txt.gz = the formatted file, with indels of rows that
     have both alleles left-aligned against the FASTA (bcftools norm), the form the
     person's data gets in cleaning, so the same indel has the same position;
   - genome positions for calling (BAM/CRAM), the 0/0 fill and the coverage report:
     REF = the FASTA base (samtools faidx); ALT = the weight file's other allele, or
     for rows without one (other_allele empty) the effect allele when it is not the
     REF, else PGS Catalog's hm_inferOtherAllele option that is not the REF.

Writes, into OUT_DIR:
  formatted/                   pgscatalog-format output and log
  scorefile_match.<build>.txt.gz  the formatted variants for pgscatalog-match
  score_variants.<build>.tsv   one row per weight-file variant with its status
                               (ok, other_allele_unknown, no_position_in_<build>,
                               chromosome_not_used, alleles_do_not_match_<build>_reference)
  score_sites.<build>.tsv.gz   CHROM POS REF,ALT (+ tabix index), FASTA chromosome names
  score_sites.<build>.txt      CHROM<TAB>POS
  prs_info.json                the weight file's "#key=value" header lines, file name,
                               columns used, columns not applied

Usage: prepare_score_sites.py WEIGHTS FASTA BUILD OUT_DIR "CHROMS" REFPOP_PFILE_PREFIX
"""
import json
import gzip
import os
import subprocess
import sys
from pathlib import Path

COMP = str.maketrans("ACGT", "TGCA")


def open_text(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def columns(header):
    """The weight-file columns to use (settings, or PGS Catalog names)."""
    env = os.environ
    hm = "hm_chr" in header and "hm_pos" in header
    col = {"chr": env.get("COL_CHR") or ("hm_chr" if hm else "chr_name"),
           "pos": env.get("COL_POS") or ("hm_pos" if hm else "chr_position"),
           "effect": env.get("COL_EFFECT") or "effect_allele",
           "other": env.get("COL_OTHER") or "other_allele",
           "weight": env.get("COL_WEIGHT") or "effect_weight"}
    need = [col[k] for k in ("chr", "pos", "effect", "weight")]
    if env.get("COL_OTHER"):
        need.append(col["other"])
    missing = [c for c in need if c not in header]
    if missing:
        sys.exit(f"weight file has no column(s) {', '.join(missing)}. Its columns are: "
                 f"{', '.join(header)}. Name the right ones with COL_CHR, COL_POS, COL_EFFECT, "
                 f"COL_OTHER, COL_WEIGHT (e.g. docker run -e COL_CHR=CHR ...)")
    return col


def read_table(path):
    """meta ({key: value} from '#key=value' lines), header, rows (lists), separator"""
    header, rows, meta, sep = None, [], {}, "\t"
    with open_text(path) as fh:
        for line in fh:
            line = line.rstrip("\n").rstrip("\r")
            if not line:
                continue
            if line.startswith("#"):
                if "=" in line:
                    k, v = line.lstrip("#").split("=", 1)
                    meta[k] = v
                continue
            if header is None:
                sep = "\t" if "\t" in line else None      # tab, else any whitespace
                header = line.split(sep)
                continue
            rows.append(line.split(sep))
    if header is None:
        sys.exit(f"no column header found in {path}")
    return meta, header, rows, sep


def pgs_format_input(weights, meta, header, rows, col, build, out_dir):
    """The file pgscatalog-format reads: the weight file itself, or a copy with PGS
    Catalog column names (custom columns) or this build in the header (lifted)."""
    custom = any(os.environ.get(k) for k in ("COL_CHR", "COL_POS", "COL_EFFECT", "COL_OTHER", "COL_WEIGHT")) \
        or not {"effect_allele", "effect_weight"} <= set(header)
    lifted = meta.get("HmPOS_build") not in (None, build)
    if not custom and not lifted:
        return weights
    copy = out_dir / ("weights_for_pgscatalog." + build + ".txt")
    with open(copy, "w") as fh:
        if custom:
            pid = os.environ.get("PRS_ID") or Path(weights).name
            fh.write(f"#pgs_id={pid}\n#trait_reported={pid}\n#genome_build={build}\n")
            fh.write("chr_name\tchr_position\teffect_allele\tother_allele\teffect_weight\n")
            for r in rows:
                d = dict(zip(header, r))
                fh.write("\t".join(d.get(col[k], "") for k in ("chr", "pos", "effect", "other", "weight")) + "\n")
        else:
            for k, v in meta.items():
                fh.write(f"#{k}={build if k == 'HmPOS_build' else v}\n")
            fh.write("\t".join(header) + "\n")
            for r in rows:
                fh.write("\t".join(r) + "\n")
    return copy


def run_format(path, build, out_dir):
    fdir = out_dir / "formatted"
    fdir.mkdir(exist_ok=True)
    tool = os.path.join(os.environ.get("PGSC_BIN", ""), "pgscatalog-format")
    r = subprocess.run([tool, "-s", str(path), "-t", build, "-o", str(fdir), "-l", str(fdir / "log_scorefiles.json")],
                       capture_output=True, text=True)
    if r.returncode:
        sys.exit("pgscatalog-format failed:\n" + r.stderr[-3000:])
    out = [p for p in fdir.iterdir() if p.name.startswith("normalised_")]
    if len(out) != 1:
        sys.exit(f"pgscatalog-format wrote {len(out)} files in {fdir}")
    with open_text(out[0]) as fh:   # gzipped or not, as pgscatalog-format names it
        head = fh.readline().rstrip("\n").split("\t")
        return head, [dict(zip(head, l.rstrip("\n").split("\t"))) for l in fh]


def fetch_bases(fasta, regions, work):
    """Return {(chrom, pos, length): sequence} using samtools faidx."""
    reg_file = work / "faidx_regions.txt"
    keys = sorted(regions)
    with open(reg_file, "w") as fh:
        for chrom, pos, length in keys:
            fh.write(f"{chrom}:{pos}-{pos + length - 1}\n")
    out = subprocess.run(["samtools", "faidx", "-r", str(reg_file), str(fasta)],
                         check=True, capture_output=True, text=True).stdout
    seqs, cur = [], None
    for line in out.splitlines():
        if line.startswith(">"):
            if cur is not None:
                seqs.append("".join(cur))
            cur = []
        else:
            cur.append(line.strip().upper())
    if cur is not None:
        seqs.append("".join(cur))
    reg_file.unlink()
    return dict(zip(keys, seqs))


def panel_alleles(refpop, sites, out_dir):
    """The reference panel's records at the given (chrom, pos): {(chrom, pos): [(REF, ALT), ...]},
    read with plink2 (multiallelic ALTs split)."""
    rng = out_dir / "panel_positions.txt"
    with open(rng, "w") as fh:
        for c, p in sorted(sites):
            fh.write(f"{c}\t{p}\t{p}\n")
    pre = out_dir / "panel_at_positions"
    r = subprocess.run(["plink2", "--pfile", refpop, "vzs", "--extract", "range", str(rng), "--output-chr", "26",
                        "--make-just-pvar", "--out", str(pre)], capture_output=True, text=True)
    out = {}
    if r.returncode and "No variants remaining" in r.stdout + r.stderr:
        return out   # the panel has none of these positions
    if r.returncode:
        sys.exit("plink2 could not read the reference panel at the score positions:\n" + r.stdout[-2000:])
    for l in open(f"{pre}.pvar"):
        if l.startswith("#"):
            continue
        f = l.rstrip("\n").split("\t")
        for alt in f[4].split(","):
            out.setdefault((f[0], int(f[1])), []).append((f[3].upper(), alt.upper()))
    for x in (rng, f"{pre}.pvar", f"{pre}.log"):
        Path(x).unlink(missing_ok=True)
    return out


def left_align_indels(variants, fasta, fai_name, work):
    """Left-align and trim usable indels with bcftools norm (as cleaning does
    to the person's data). REF/ALT keep their roles, so effect_is stays valid."""
    indels = [v for v in variants if v["status"] == "ok" and len(v["ref"]) != len(v["alt"])]
    if not indels:
        return
    contigs = "".join(f"##contig=<ID={n}>\n" for n in fai_name.values())
    tmp = work / "indels.vcf"
    with open(tmp, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n" + contigs + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for v in sorted(indels, key=lambda v: (fai_name[v["chrom"]], int(v["pos"]))):
            fh.write(f"{fai_name[v['chrom']]}\t{v['pos']}\t{v['row']}\t{v['ref']}\t{v['alt']}\t.\t.\t.\n")
    out = subprocess.run(f"bcftools sort {tmp} | bcftools norm -f {fasta} -c x - | bcftools query -f '%ID\\t%POS\\t%REF\\t%ALT\\n'",
                         shell=True, check=True, capture_output=True, text=True).stdout
    tmp.unlink()
    by_row = {str(v["row"]): v for v in indels}
    for l in out.splitlines():
        row, pos, ref, alt = l.split("\t")
        v = by_row[row]
        v["pos"], v["ref"], v["alt"] = pos, ref, alt


def main(weights, fasta, build, out_dir, chroms, refpop):
    used = {c.replace("chr", "") for c in chroms.split()}
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    meta, header, rows, _ = read_table(weights)
    col = columns(header)
    fhead, frows = run_format(pgs_format_input(weights, meta, header, rows, col, build, out_dir), build, out_dir)
    raw = [dict(zip(header, r)) for r in rows]

    # FASTA chromosome names, keyed by the name without "chr" (handles 1 vs chr1)
    fai_name = {l.split("\t")[0].replace("chr", ""): l.split("\t")[0] for l in open(str(fasta) + ".fai")}
    variants, regions = [], set()
    for f in frows:
        i = int(f["row_nr"])
        r = raw[i] if i < len(raw) else {}
        chrom = f["chr_name"].replace("chr", "")
        pos = f["chr_position"]
        ea = f["effect_allele"].upper()
        oa = f["other_allele"].upper()
        infer = [] if oa else [x for x in (r.get("hm_inferOtherAllele") or "").upper().replace(",", "/").split("/") if x]
        v = {"row": i + 1, "rsID": r.get("hm_rsID") or r.get("rsID") or ".",
             "chrom": chrom, "pos": pos, "pos_weight_file": pos, "effect_allele": ea, "other_allele": oa,
             "effect_weight": f["effect_weight"], "ref": "", "alt": "", "effect_is": "",
             "weight_strand_flipped": "no", "ambiguous": "no", "status": "",
             "other_allele_from": "weights" if oa else "", "_infer": infer}
        if not pos.isdigit() or chrom not in fai_name:
            v["status"] = "no_position_in_" + build
        elif chrom not in used:
            v["status"] = "chromosome_not_used"
        elif not ea:
            v["status"] = "other_allele_unknown"
        else:
            p = int(pos)
            for a in [ea, oa] + infer:
                if a:
                    regions.add((fai_name[chrom], p, len(a)))
        variants.append(v)

    # rows without an other allele (user, Round 60: include them as PGS Catalog does):
    # the variant is the one the reference panel has at that position with the effect
    # allele (pgscatalog-match's no_oa matching uses the target's own variant the same way).
    # The panel is read first so the genome bases for its alleles' lengths are fetched too
    # (an indel's REF can be longer than the effect allele).
    noa = {(v["chrom"], int(v["pos"])) for v in variants if not v["status"] and not v["other_allele"]}
    panel = panel_alleles(refpop, noa, out_dir) if noa else {}
    for (c, p), recs in panel.items():
        for r_, a_ in recs:
            regions.add((fai_name[c], p, len(r_)))
            regions.add((fai_name[c], p, len(a_)))
    bases = fetch_bases(fasta, regions, out_dir) if regions else {}

    for v in variants:
        if v["status"]:
            continue
        chrom, p, ea, oa = fai_name[v["chrom"]], int(v["pos"]), v["effect_allele"], v["other_allele"]
        if not oa:   # no other allele in the weight file: the panel's variant with the effect allele
            here = [(r_, a_) for r_, a_ in panel.get((v["chrom"], p), []) if bases.get((chrom, p, len(r_))) == r_]
            flip = "no"
            recs = [x for x in here if ea in x]
            if not recs and len(ea) == 1:   # effect allele on the other strand (as no_oa_*_flip)
                recs = [x for x in here if ea.translate(COMP) in x]
                flip = "yes" if recs else "no"
            e = ea.translate(COMP) if flip == "yes" else ea
            if len(recs) > 1 and v["_infer"]:   # several: the one PGS Catalog's harmonisation names
                inf = [i.translate(COMP) for i in v["_infer"]] if flip == "yes" else v["_infer"]
                recs = [x for x in recs if (x[1] if x[0] == e else x[0]) in inf]
            if len(recs) == 1:
                v["ref"], v["alt"] = recs[0]
                v["effect_is"] = "ref" if e == v["ref"] else "alt"
                v["weight_strand_flipped"] = flip
                v["other_allele_from"] = "reference_panel"
            else:   # not in the panel (or not one variant): harmonisation's options, if one fits
                if bases.get((chrom, p, len(ea))) == ea:
                    alts = [x for x in v["_infer"] if bases.get((chrom, p, len(x))) != x]
                    if len(alts) == 1:
                        v["ref"], v["alt"], v["effect_is"] = ea, alts[0], "ref"
                elif len(ea) == 1 and bases.get((chrom, p, 1)):
                    v["ref"], v["alt"], v["effect_is"] = bases.get((chrom, p, 1)), ea, "alt"
                if v["ref"]:
                    v["other_allele_from"] = "hm_inferOtherAllele" if v["effect_is"] == "ref" else "genome"
            v["status"] = "ok" if v["ref"] else "other_allele_unknown"
            continue
        if {ea, oa} in ({"A", "T"}, {"C", "G"}):
            v["ambiguous"] = "yes"
        e_ref = bases.get((chrom, p, len(ea))) == ea
        o_ref = bases.get((chrom, p, len(oa))) == oa
        if o_ref and not e_ref:
            v["ref"], v["alt"], v["effect_is"] = oa, ea, "alt"
        elif e_ref and not o_ref:
            v["ref"], v["alt"], v["effect_is"] = ea, oa, "ref"
        elif v["ambiguous"] == "no" and len(ea) == len(oa) == 1:
            # weight file alleles on the opposite strand
            ec, oc = ea.translate(COMP), oa.translate(COMP)
            if bases.get((chrom, p, 1)) == oc:
                v["ref"], v["alt"], v["effect_is"], v["weight_strand_flipped"] = oc, ec, "alt", "yes"
            elif bases.get((chrom, p, 1)) == ec:
                v["ref"], v["alt"], v["effect_is"], v["weight_strand_flipped"] = ec, oc, "ref", "yes"
        if v["ref"]:
            v["status"] = "ok"
        else:
            v["status"] = "alleles_do_not_match_" + build + "_reference"

    # every usable indel left-aligned, as cleaning does to the person's data (also rows
    # whose other allele came from the panel: the panel does not normalise its indels)
    left_align_indels(variants, fasta, fai_name, out_dir)

    # the formatted variants for pgscatalog-match; usable indels written at their
    # left-aligned position with both alleles, so they match the person's normalised record
    by_row = {v["row"]: v for v in variants}
    with gzip.open(out_dir / f"scorefile_match.{build}.txt.gz", "wt") as fh:
        fh.write("\t".join(fhead) + "\n")
        for f in frows:
            v = by_row[int(f["row_nr"]) + 1]
            if v["status"] == "ok" and len(v["ref"]) != len(v["alt"]):
                f = dict(f)
                f["chr_position"] = v["pos"]
                f["effect_allele"], f["other_allele"] = ((v["ref"], v["alt"]) if v["effect_is"] == "ref"
                                                         else (v["alt"], v["ref"]))
            fh.write("\t".join(f[k] for k in fhead) + "\n")

    cols = ["row", "rsID", "chrom", "pos", "pos_weight_file", "effect_allele", "other_allele",
            "effect_weight", "ref", "alt", "effect_is", "weight_strand_flipped", "ambiguous", "status",
            "other_allele_from"]
    with open(out_dir / f"score_variants.{build}.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for v in variants:
            fh.write("\t".join(str(v[c]) for c in cols) + "\n")

    ok = sorted({(v["chrom"], int(v["pos"]), v["ref"], v["alt"]) for v in variants if v["status"] == "ok"},
                key=lambda x: (int(x[0]) if x[0].isdigit() else 99, x[1]))
    sites_tsv = out_dir / f"score_sites.{build}.tsv"
    with open(sites_tsv, "w") as fh:
        for chrom, pos, ref, alt in ok:
            fh.write(f"{fai_name[chrom]}\t{pos}\t{ref},{alt}\n")
    subprocess.run(["bgzip", "-f", str(sites_tsv)], check=True)
    subprocess.run(["tabix", "-f", "-s1", "-b2", "-e2", str(sites_tsv) + ".gz"], check=True)
    with open(out_dir / f"score_sites.{build}.txt", "w") as fh:
        for chrom, pos, _, _ in ok:
            fh.write(f"{fai_name[chrom]}\t{pos}\n")

    info = dict(meta)
    info["weight_file"] = Path(weights).name
    info["columns_used"] = col
    # columns this pipeline does NOT apply (scored as a plain additive weight);
    # recorded so a score that needs them is noticed
    special = ("is_haplotype", "is_diplotype", "is_dominant", "is_recessive",
               "dosage_0_weight", "dosage_1_weight", "dosage_2_weight", "is_interaction")
    info["columns_not_applied"] = {
        c: sum(1 for r in raw if (r.get(c) or "").strip().lower() not in ("", "false", "0", "na"))
        for c in special if c in header}
    json.dump(info, open(out_dir / "prs_info.json", "w"), indent=2)

    counts = {}
    for v in variants:
        counts[v["status"]] = counts.get(v["status"], 0) + 1
    print(f"weights: {len(variants)} variants; " +
          ", ".join(f"{k}={n}" for k, n in sorted(counts.items())) +
          f"; genome_build in header={meta.get('genome_build', 'NA')}"
          f"; HmPOS_build={meta.get('HmPOS_build', 'NA')}", file=sys.stderr)


if __name__ == "__main__":
    if len(sys.argv) != 7:
        sys.exit(__doc__)
    main(*sys.argv[1:])
