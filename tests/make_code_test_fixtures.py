#!/usr/bin/env python3
"""CODE TEST FIXTURES ONLY. Not genetic data, not used by the pipeline.

Builds a tiny fake world so every code path of the pipeline can be run:
  toy GRCh37 genome (chromosomes 21, 22, named "21"; 200 kb each) and a toy
  GRCh38 genome (named "chr21", same sequence shifted by 1,000 bp), chain files
  in both directions, and the panel, map and weights for EACH build,
  a toy phased reference panel (200 people, haplotypes copied from 12 founders),
  a toy genetic map, a toy weight file in PGS Catalog harmonized format,
  and one toy person as: array-like VCF (GRCh37), the same as PLINK,
  the same lifted to GRCh38, and paired-end FASTQ reads.
  One score variant is an INSERTION (chr21:100001), present in the panels and
  in the array VCFs (person heterozygous) but NOT in the FASTQ reads.
The person's true genotypes are written so imputation accuracy can be checked.

Usage: make_code_test_fixtures.py OUT_DIR
"""
import gzip
import random
import sys
from pathlib import Path

R = random.Random(7)
BASES = "ACGT"
COMP = str.maketrans("ACGT", "TGCA")
CHROMS = ["21", "22"]
LEN = 200_000
SHIFT = 1000  # GRCh38 toy = SHIFT random bases + GRCh37 toy sequence


def write_fasta(path, seqs):
    with open(path, "w") as fh:
        for name, s in seqs.items():
            fh.write(f">{name}\n")
            for i in range(0, len(s), 60):
                fh.write(s[i:i + 60] + "\n")


def mosaic(founders, n_sites):
    """haplotype as a mosaic of founder haplotypes (gives LD structure)"""
    out, f = [], R.randrange(len(founders))
    for i in range(n_sites):
        if R.random() < 0.02:
            f = R.randrange(len(founders))
        a = founders[f][i]
        if R.random() < 0.003:
            a = 1 - a
        out.append(a)
    return out


def main(out):
    out = Path(out)
    for d in ("genome", "imputation_panel", "genetic_maps", "chain_files", "prs_weights", "person"):
        (out / d).mkdir(parents=True, exist_ok=True)

    g37 = {c: "".join(R.choice(BASES) for _ in range(LEN)) for c in CHROMS}
    g38 = {c: "".join(R.choice(BASES) for _ in range(SHIFT)) + g37[c] for c in CHROMS}
    write_fasta(out / "genome/toy_GRCh37.fasta", g37)
    write_fasta(out / "genome/toy_GRCh38.fasta", {f"chr{c}": s for c, s in g38.items()})
    with open(out / "chain_files/toy_GRCh38_to_GRCh37.chain", "w") as fh:
        for i, c in enumerate(CHROMS, 1):
            fh.write(f"chain 1000 {c} {LEN + SHIFT} + {SHIFT} {LEN + SHIFT} {c} {LEN} + 0 {LEN} {i}\n{LEN}\n\n")
    with open(out / "chain_files/toy_GRCh37_to_GRCh38.chain", "w") as fh:
        for i, c in enumerate(CHROMS, 1):
            fh.write(f"chain 1000 {c} {LEN} + 0 {LEN} {c} {LEN + SHIFT} + {SHIFT} {LEN + SHIFT} {i}\n{LEN}\n\n")

    sites = {}      # chrom -> list of (pos, ref, alt), panel sites
    extra = {}      # chrom -> list of (pos, ref, alt), variable sites NOT in the panel
    for c in CHROMS:
        pos = sorted(R.sample(range(500, LEN - 500), 1100))
        s = []
        for j, p in enumerate(pos):
            ref = g37[c][p - 1]
            # make every 25th site an ambiguous A/T or C/G SNP
            alt = ref.translate(COMP) if j % 25 == 0 else R.choice([b for b in BASES if b != ref and b != ref.translate(COMP)])
            s.append((p, ref, alt))
        sites[c] = s[:1000]
        extra[c] = s[1000:]  # 100 sites kept out of the panel

    # founders + panel + the person (person is NOT a panel member)
    hap_all = {}
    for c in CHROMS:
        allsites = sorted(sites[c] + extra[c])
        n = len(allsites)
        founders = [[1 if R.random() < R.uniform(0.05, 0.5) else 0 for _ in range(n)] for _ in range(12)]
        hap_all[c] = (allsites, [mosaic(founders, n) for _ in range(402)])

    samples = [f"REF{i:03d}" for i in range(200)]
    for c in CHROMS:
        allsites, haps = hap_all[c]
        panel_set = set(sites[c])
        with gzip.open(out / f"imputation_panel/toy_panel.chr{c}.vcf.gz", "wt") as fh:
            fh.write("##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n")
            fh.write(f"##contig=<ID={c},length={LEN}>\n")
            fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples) + "\n")
            for k, (p, ref, alt) in enumerate(allsites):
                if (p, ref, alt) not in panel_set:
                    continue
                gts = "\t".join(f"{haps[2*i][k]}|{haps[2*i+1][k]}" for i in range(200))
                fh.write(f"{c}\t{p}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT\t{gts}\n")
        with open(out / f"genetic_maps/toy.chr{c}.map", "w") as fh:
            for p in range(0, LEN + 1, 10_000):
                fh.write(f"{c}\t.\t{p / 1e6 * 1.0:.4f}\t{max(p, 1)}\n")
        # GRCh38 panel and map: same people, positions + SHIFT, "chr" names
        with gzip.open(out / f"imputation_panel/toy_panel38.chr{c}.vcf.gz", "wt") as fh:
            fh.write("##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n")
            fh.write(f"##contig=<ID=chr{c},length={LEN + SHIFT}>\n")
            fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples) + "\n")
            for k, (p, ref, alt) in enumerate(allsites):
                if (p, ref, alt) not in panel_set:
                    continue
                gts = "\t".join(f"{haps[2*i][k]}|{haps[2*i+1][k]}" for i in range(200))
                fh.write(f"chr{c}\t{p + SHIFT}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT\t{gts}\n")
        with open(out / f"genetic_maps/toy38.chr{c}.map", "w") as fh:
            for p in range(0, LEN + 1, 10_000):
                fh.write(f"chr{c}\t.\t{p / 1e6 * 1.0:.4f}\t{max(p, 1) + SHIFT}\n")

    # the person: haplotypes 400/401
    truth = {}
    for c in CHROMS:
        allsites, haps = hap_all[c]
        for k, (p, ref, alt) in enumerate(allsites):
            truth[(c, p)] = (ref, alt, haps[400][k], haps[401][k])
    with open(out / "person/truth_genotypes.tsv", "w") as fh:
        fh.write("chrom\tpos\tref\talt\tdosage_alt\n")
        for (c, p), (ref, alt, h1, h2) in sorted(truth.items(), key=lambda x: (x[0][0], x[0][1])):
            fh.write(f"{c}\t{p}\t{ref}\t{alt}\t{h1 + h2}\n")

    # weight file: 150 panel sites + 30 non-panel sites per chromosome, plus edge cases
    rows = []
    for c in CHROMS:
        chosen = R.sample(sites[c], 150) + R.sample(extra[c], 30)
        for p, ref, alt in chosen:
            ea, oa = (alt, ref) if R.random() < 0.5 else (ref, alt)
            rows.append([c, p, ea, oa])
    # 6 rows with alleles given on the opposite strand (non-ambiguous only)
    flipped = 0
    for r in rows:
        if flipped < 6 and {r[2], r[3]} not in ({"A", "T"}, {"C", "G"}):
            r[2], r[3] = r[2].translate(COMP), r[3].translate(COMP)
            flipped += 1
    # alleles that match neither strand of the reference
    c, p = "22", 150_001
    b = g37[c][p - 1]
    bad = [x for x in BASES if x not in (b, b.translate(COMP))]
    rows.append([c, p, bad[0], bad[1]])
    rows.append(["22", "", "A", "G"])       # no GRCh37 position
    rows.append(["21", 777, "A", ""])       # no other allele
    weights = [round(R.gauss(0, 0.01), 6) for _ in rows]
    for build, shift in (("GRCh37", 0), ("GRCh38", SHIFT)):
        with gzip.open(out / f"prs_weights/TOY000001_hmPOS_{build}.txt.gz", "wt") as fh:
            fh.write("###PGS CATALOG SCORING FILE - TOY FOR CODE TESTS\n#format_version=2.0\n#pgs_id=TOY000001\n"
                     "#trait_reported=toy trait\n")
            fh.write(f"#genome_build=GRCh37\n#HmPOS_build={build}\n#HmPOS_date=2026-01-01\n")
            fh.write("rsID\tchr_name\tchr_position\teffect_allele\tother_allele\teffect_weight\thm_source\thm_rsID\thm_chr\thm_pos\thm_inferOtherAllele\n")
            for i, (c, p, ea, oa) in enumerate(rows):
                hp = p + shift if p != "" else ""
                fh.write(f"rs{i+1}\t{c}\t{p}\t{ea}\t{oa}\t{weights[i]}\tToy\trs{i+1}\t{c}\t{hp}\t\n")

    # array-like VCF: 35% of panel sites + 10 non-panel score sites per chromosome,
    # "chr" names, unphased, ~1/3 of records with REF/ALT swapped (as arrays often are)
    score_extra = {(r[0], r[1]) for r in rows if r[1] != "" and (r[0], r[1]) in {(c, p) for c in CHROMS for p, _, _ in extra[c]}}
    def array_records(shift):
        recs = []
        for c in CHROMS:
            allsites, _ = hap_all[c]
            panel_pick = set(R.sample(sites[c], 350))
            extra_pick = [s for s in extra[c] if (c, s[0]) in score_extra][:10]
            for p, ref, alt in sorted(panel_pick | set(extra_pick)):
                _, _, h1, h2 = truth[(c, p)]
                d = h1 + h2
                gt = {0: "0/0", 1: "0/1", 2: "1/1"}[d]
                r_, a_ = ref, alt
                if R.random() < 0.33:
                    r_, a_ = alt, ref
                    gt = {0: "1/1", 1: "0/1", 2: "0/0"}[d]
                recs.append((c, p + shift, r_, a_, gt))
        return recs
    R.seed(11)
    recs37 = array_records(0)
    def write_vcf(path, recs, contig_len):
        with open(path, "w") as fh:
            fh.write("##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n")
            for c in CHROMS:
                fh.write(f"##contig=<ID=chr{c},length={contig_len}>\n")
            fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPERSON1\n")
            for c, p, r_, a_, gt in recs:
                fh.write(f"chr{c}\t{p}\t.\t{r_}\t{a_}\t.\tPASS\t.\tGT\t{gt}\n")
    write_vcf(out / "person/person_array_GRCh37.vcf", recs37, LEN)
    write_vcf(out / "person/person_array_GRCh38.vcf", [(c, p + SHIFT, r_, a_, gt) for c, p, r_, a_, gt in recs37], LEN + SHIFT)

    # paired-end reads, 2 x 100 bp, ~25x, from the person's two haplotypes
    def hap_seq(c, which):
        s = list(g37[c])
        for (cc, p), (ref, alt, h1, h2) in truth.items():
            if cc == c and (h1 if which == 0 else h2):
                s[p - 1] = alt
        return "".join(s)
    seqs = {(c, w): hap_seq(c, w) for c in CHROMS for w in (0, 1)}
    with gzip.open(out / "person/person_R1.fastq.gz", "wt") as f1, gzip.open(out / "person/person_R2.fastq.gz", "wt") as f2:
        n = 0
        for (c, w), s in seqs.items():
            for _ in range(LEN * 25 // 2 // 200 // 2 * 2):
                start = R.randrange(0, LEN - 400)
                frag = s[start:start + R.randint(300, 400)]
                r1, r2 = frag[:100], frag[-100:].translate(COMP)[::-1]
                n += 1
                q = "I" * 100
                f1.write(f"@read{n}/1\n{r1}\n+\n{q}\n")
                f2.write(f"@read{n}/2\n{r2}\n+\n{q}\n")
    # one insertion score variant (added last, so all random draws above are unchanged)
    c, p = "21", 100_001
    while any(q == p for q, _, _ in sites[c] + extra[c]):
        p += 7
    ref = g37[c][p - 1]
    alt = ref + "T"
    def insert_sorted(path, line, pos_of, opener=open):
        with opener(path, "rt") as fh:
            lines = fh.read().splitlines()
        head = [l for l in lines if l.startswith("#")]
        body = [l for l in lines if not l.startswith("#")] + [line]
        body.sort(key=lambda l: (l.split("\t")[0], int(l.split("\t")[1])))
        with opener(path, "wt") as fh:
            fh.write("\n".join(head + body) + "\n")
    for build, shift, name in (("GRCh37", 0, "toy_panel"), ("GRCh38", SHIFT, "toy_panel38")):
        cc = c if build == "GRCh37" else f"chr{c}"
        gts = "\t".join(f"{int(R.random() < 0.3)}|{int(R.random() < 0.3)}" for _ in range(200))
        insert_sorted(out / f"imputation_panel/{name}.chr{c}.vcf.gz",
                      f"{cc}\t{p + shift}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT\t{gts}", None, gzip.open)
        with gzip.open(out / f"prs_weights/TOY000001_hmPOS_{build}.txt.gz", "at") as fh:
            fh.write(f"rsINS\t{c}\t{p}\t{alt}\t{ref}\t0.02\tToy\trsINS\t{c}\t{p + shift}\t\n")
        insert_sorted(out / f"person/person_array_{build}.vcf",
                      f"chr{c}\t{p + shift}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT\t0/1", None)
    with open(out / "person/truth_genotypes.tsv", "a") as fh:
        fh.write(f"{c}\t{p}\t{ref}\t{alt}\t1\n")
    open(out / "person/indel_site.txt", "w").write(f"{c}\t{p}\n")
    print(f"fixtures written to {out}", file=sys.stderr)


if __name__ == "__main__":
    main(sys.argv[1])
