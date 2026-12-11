#!/usr/bin/env bash
# Runs every input path of the pipeline, on BOTH genome builds, on the toy
# code-test fixtures, and checks the genotypes against the toy person's true
# genotypes; then runs the PRS step (12_score_prs.sh) and checks the person's
# raw score against a hand calculation from the true genotypes.
# CODE TESTS ONLY: proves the scripts work; says nothing about real data.
#
# Inside the container:  bash /app/tests/run_code_tests.sh
set -euo pipefail
T=/tmp/codetest
SHIFT=1000   # toy GRCh38 positions = toy GRCh37 positions + 1000
rm -rf "$T"; mkdir -p "$T"
python3 /app/tests/make_code_test_fixtures.py "$T/fx"
cd "$T/fx"
for b in GRCh37 GRCh38; do
  samtools faidx genome/toy_$b.fasta
  bwa index genome/toy_$b.fasta 2>/dev/null
done
for f in imputation_panel/*.vcf.gz; do zcat "$f" | bgzip > x && mv x "$f"; done
bgzip -kf person/person_array_GRCh37.vcf && tabix -f -p vcf person/person_array_GRCh37.vcf.gz
for c in 21 22; do bcftools view -r chr$c person/person_array_GRCh37.vcf.gz -Oz -o person/split_chr$c.vcf.gz; done
mkdir -p person/plink
plink2 --vcf person/person_array_GRCh37.vcf --make-bed --out person/plink/person >/dev/null
# GRCh38 PLINK set with chromosomes named 1..22 (as real arrays do), no contig info
plink2 --vcf person/person_array_GRCh38.vcf --make-bed --out person/plink/person38 >/dev/null

# toy reference population for the PRS step (made from the toy panels):
# 200 people, the first 60 labelled MID, the first 10 listed as related
mkdir -p refpop pca
for b in GRCh37 GRCh38; do
  n=toy_panel; [[ $b == GRCh38 ]] && n=toy_panel38
  bcftools concat imputation_panel/$n.chr21.vcf.gz imputation_panel/$n.chr22.vcf.gz -Oz -o refpop/$b.vcf.gz 2>/dev/null
  # 600-letter insertions (any allele length must work, and several of them at once):
  # 5 bp after the first score variant, and at the positions of two panel SNPs
  python3 - refpop/$b.vcf.gz genome/toy_$b.fasta prs_weights/TOY000001_hmPOS_$b.txt.gz refpop/long_$b.txt <<'EOF2'
import gzip, subprocess, sys, random
vcf, fasta, weights, out = sys.argv[1:]
r = next(l.split("\t") for l in gzip.open(weights, "rt") if not l.startswith(("#", "rsID")) and l.split("\t")[9])
lines = gzip.open(vcf, "rt").read().splitlines()
chrom = next(l for l in lines if not l.startswith("#")).split("\t")[0]
pos = int(r[9]) + 5
base = subprocess.run(["samtools", "faidx", fasta, f"{chrom}:{pos}-{pos}"], capture_output=True, text=True).stdout.split("\n")[1]
n = len(lines[-1].split("\t")) - 9
data = [l for l in lines if not l.startswith("#")]
random.seed(5)
sites = [(chrom, pos, base)] + [(l.split("\t")[0], int(l.split("\t")[1]), l.split("\t")[3]) for l in random.sample(data, 2)]
recs = [f"{c}\t{p}\t.\t{b}\t{b + 'A' * 600}\t.\tPASS\t.\tGT\t" + "\t".join(random.choice(["0|0", "0|1", "1|0"]) for _ in range(n))
        for c, p, b in sites]
# an insertion X>XY and a deletion XY>X at one position, 12 bp after the first score
# variant: alphabetical-order IDs would be the same for both
q = pos + 7
two = subprocess.run(["samtools", "faidx", fasta, f"{chrom}:{q}-{q + 1}"], capture_output=True, text=True).stdout.split("\n")[1]
gts = lambda: "\t".join(random.choice(["0|0", "0|1", "1|0"]) for _ in range(n))
recs += [f"{chrom}\t{q}\t.\t{two[0]}\t{two}\t.\tPASS\t.\tGT\t{gts()}",
         f"{chrom}\t{q}\t.\t{two}\t{two[0]}\t.\tPASS\t.\tGT\t{gts()}"]
# one record gets an INFO tag that is not declared in the header (real reference files have them)
k = min(range(len(data)), key=lambda i: abs(int(data[i].split("\t")[1]) - pos))   # inside a score window
f0 = data[k].split("\t"); f0[7] = "AC=1;UNDECLARED_TAG=1"; data[k] = "\t".join(f0)
head = [l for l in lines if l.startswith("#")]
head.insert(len(head) - 1, '##INFO=<ID=AC,Number=A,Type=Integer,Description="declared tag">')
body = data + recs
body.sort(key=lambda l: (l.split("\t")[0], int(l.split("\t")[1])))
with gzip.open(vcf, "wt") as f:
    f.write("\n".join(head + body) + "\n")
open(out, "w").write("".join(f"{c}\t{p}\t{b}\n" for c, p, b in sites))
EOF2
  plink2 --vcf refpop/$b.vcf.gz --set-all-var-ids @:#:\$r:\$a --new-id-max-allele-len 1000 --make-pgen vzs --out refpop/${b}_TOY_ALL >/dev/null
  python3 - refpop/${b}_TOY_ALL.psam refpop/${b}_TOY.king.cutoff.out.id <<'EOF'
import sys
ids = [l.split()[0] for l in open(sys.argv[1]).readlines()[1:]]
pops = ["EUR", "AFR", "EAS"]
with open(sys.argv[1], "w") as f:
    f.write("#IID\tSEX\tSuperPop\tPopulation\n")   # like the HGDP+1kGP .psam
    for k, i in enumerate(ids):
        sp = 'MID' if k < 60 else pops[k % 3]
        f.write(f"{i}\tNA\t{sp}\t{sp}_pop\n")
open(sys.argv[2], "w").write("#IID\n" + "".join(i + "\n" for i in ids[:10]))
EOF
done
echo -e "21\t1\t1500\t1" > pca/high-LD-regions-hg19-GRCh37.txt
echo -e "21\t1\t2500\t1" > pca/high-LD-regions-hg38-GRCh38.txt

# the DEFAULT paths in config.sh must resolve to the real reference file names
defaults=$(env -i PATH="$PATH" REF_DIR=/R bash -c 'source /app/pipeline/lib.sh; echo "$WEIGHTS_DIR"
  for b in GRCh37 GRCh38; do chr_path "$(build_var PANEL_PATTERN $b)" 22; chr_path "$(build_var MAP_PATTERN $b)" 22;
    build_var REFPOP $b; build_var REFPOP_KING $b; build_var HIGH_LD $b; done')
expected="/R/prs_weights
/R/imputation/panels/GRCh37/chr22.1kg.phase3.v5a.b37.bref3
/R/imputation/genetic_maps/GRCh37/plink.chr22.GRCh37.map
/R/reference_population/hgdp_1kgp/GRCh37/GRCh37_HGDP+1kGP_ALL
/R/reference_population/hgdp_1kgp/GRCh37/GRCh37_HGDP+1kGP.king.cutoff.out.id
/R/pca/high-LD-regions-hg19-GRCh37.txt
/R/imputation/panels/GRCh38/hgdp1kgp_chr22.bref3
/R/imputation/genetic_maps/GRCh38/chr_in_chrom_field/plink.chrchr22.GRCh38.map
/R/reference_population/hgdp_1kgp/GRCh38/GRCh38_HGDP+1kGP_ALL
/R/reference_population/hgdp_1kgp/GRCh38/GRCh38_HGDP+1kGP.king.cutoff.out.id
/R/pca/high-LD-regions-hg38-GRCh38.txt"
fail=0
if [[ "$defaults" == "$expected" ]]; then
  echo "PASS paths  config.sh defaults resolve to the real reference file names"
else
  echo "FAIL paths  config.sh defaults:"; echo "$defaults"; fail=1
fi

# weight files are found by name in $REF_DIR/prs_weights (TOY000001_hmPOS_GRCh37/38)
export APP_DIR=$T/app REF_DIR=$T/fx CHROMS="21 22" PRS_ID=TOY000001
# our methods only (the PGS Catalog method is tested on its own runs below): the main
# result fitted on ALL, and MID's own fit, so both sets' fits are checked
export METHODS=FullAdj_Global,MidEastOnlyAdj_MiddleEast
# the toy score matches 29% of its variants: the match-rate stop (Round 78) is off here,
# and tested on its own below with the default MATCH_STOP 0.5
export MATCH_STOP=0
# toy files are tiny: count every variants-only toy file as WGS unless its header says
# exome (the WGS/exome check has its own tests below with the real thresholds)
export SEQTYPE_WGS_MIN_VARIANTS=1 SEQTYPE_EXOME_MAX_VARIANTS=0
export FASTA_GRCh37=$T/fx/genome/toy_GRCh37.fasta FASTA_GRCh38=$T/fx/genome/toy_GRCh38.fasta
mkdir -p $T/fx/weights_37only $T/fx/weights_dup
cp $T/fx/prs_weights/TOY000001_hmPOS_GRCh37.txt.gz $T/fx/weights_37only/
cp $T/fx/prs_weights/TOY000001_hmPOS_GRCh38.txt.gz $T/fx/weights_dup/TOY000001_a_GRCh38.txt.gz
cp $T/fx/prs_weights/TOY000001_hmPOS_GRCh38.txt.gz $T/fx/weights_dup/TOY000001_b_GRCh38.txt.gz
# a non-PGS weight file: other column names, space-separated, no header lines
# (same variants and weights as TOY000001 GRCh38, rows without a position or other allele left out)
python3 - $T/fx/prs_weights/TOY000001_hmPOS_GRCh38.txt.gz $T/fx/prs_weights/mycustom_score_GRCh38.txt <<'EOF'
import gzip, sys
rows = [l.rstrip("\n").split("\t") for l in gzip.open(sys.argv[1], "rt") if not l.startswith("#")]
h = rows[0]
with open(sys.argv[2], "w") as f:
    f.write("SNP CHR BP A1 A2 BETA\n")
    for r in rows[1:]:
        d = dict(zip(h, r))
        if d["hm_pos"] and d["other_allele"]:
            f.write(f"{d['rsID']} {d['hm_chr']} {d['hm_pos']} {d['effect_allele']} {d['other_allele']} {d['effect_weight']}\n")
EOF
export PANEL_PATTERN_GRCh37="$T/fx/imputation_panel/toy_panel.chr{CHR}.vcf.gz"
export PANEL_PATTERN_GRCh38="$T/fx/imputation_panel/toy_panel38.chr{CHR}.vcf.gz"
export MAP_PATTERN_GRCh37="$T/fx/genetic_maps/toy.chr{CHR}.map"
export MAP_PATTERN_GRCh38="$T/fx/genetic_maps/toy38.chr{CHR}.map"
export CHAIN_GRCh37_to_GRCh38=$T/fx/chain_files/toy_GRCh37_to_GRCh38.chain
export CHAIN_GRCh38_to_GRCh37=$T/fx/chain_files/toy_GRCh38_to_GRCh37.chain
export REFPOP_GRCh37=$T/fx/refpop/GRCh37_TOY_ALL REFPOP_GRCh38=$T/fx/refpop/GRCh38_TOY_ALL
export REFPOP_KING_GRCh37=$T/fx/refpop/GRCh37_TOY.king.cutoff.out.id
export REFPOP_KING_GRCh38=$T/fx/refpop/GRCh38_TOY.king.cutoff.out.id
export HIGH_LD_GRCh37=$T/fx/pca/high-LD-regions-hg19-GRCh37.txt
export HIGH_LD_GRCh38=$T/fx/pca/high-LD-regions-hg38-GRCh38.txt

P=/app/pipeline
X=$T/fx/person
R=$APP_DIR/data/results
W=$APP_DIR/data/work
# Round 71: cached steps sit in folders named by their key (clean_KEY, align_KEY, gvcf_KEY)
cdir() { cat "$W/$1/${2:-TOY000001}/input/out/clean_dir"; }      # the cleaning a run used
one() { local m=($1); [[ ${#m[@]} == 1 && -e ${m[0]} ]] || { echo "FAIL one   not exactly one match for $1" >&2; return 1; }; echo "${m[0]}"; }
run() {   # run NAME [VAR=VALUE ...] -- FILES
  local name=$1; shift
  local envs=()
  while [[ $1 != -- ]]; do envs+=("$1"); shift; done; shift
  if env "${envs[@]}" bash $P/run_pipeline.sh "$name" input "$@" > "$T/$name.log" 2>&1; then
    echo "PASS run   $name"
  else
    echo "FAIL run   $name (log: $T/$name.log)"; fail=1
  fi
}
expect_stop() {   # expect_stop NAME "MESSAGE" COMMAND...
  local name=$1 msg=$2; shift 2
  if "$@" > "$T/$name.log" 2>&1; then
    echo "FAIL stop   $name ran but should have stopped"; fail=1
  elif grep -q "$msg" "$T/$name.log"; then
    echo "PASS stop   $name (stopped: $msg)"
  else
    echo "FAIL stop   $name (wrong error, see $T/$name.log)"; fail=1
  fi
}
run vcf37        -- $X/person_array_GRCh37.vcf
run vcfsplit     -- $X/split_chr21.vcf.gz $X/split_chr22.vcf.gz
run plink37      -- $X/plink/person.bed
run vcf38        -- $X/person_array_GRCh38.vcf
run plink38      -- $X/plink/person38.bed
run vcf38_lift   WEIGHTS_DIR=$T/fx/weights_37only -- $X/person_array_GRCh38.vcf
run fastq37      FASTQ_ALIGN_BUILD=GRCh37 -- $X/person_R1.fastq.gz $X/person_R2.fastq.gz
run bam37        -- $(one "$W/fastq37/inputs/input/align_*/aligned.bam")
run fastq38      FASTQ_ALIGN_BUILD=GRCh38 -- $X/person_R1.fastq.gz $X/person_R2.fastq.gz
run bam38        -- $(one "$W/fastq38/inputs/input/align_*/aligned.bam")
# CRAM: the toy BAM compressed against the GRCh37 FASTA, with its .crai
samtools view -C -T $FASTA_GRCh37 -o $T/person37.cram $(one "$W/fastq37/inputs/input/align_*/aligned.bam") && samtools index $T/person37.cram
run cram37       -- $T/person37.cram
# a VCF whose header has only ##fileformat and #CHROM (no contig/FILTER/INFO/FORMAT
# lines): 05 adds the missing lines (bcftools reheader); same genotypes as the full file
{ echo '##fileformat=VCFv4.2'; grep -v '^##' $X/person_array_GRCh37.vcf; } > $T/nohdr.vcf
run vcfnohdr     -- $T/nohdr.vcf
if grep -q "header line(s) missing" $T/vcfnohdr.log \
   && cmp -s <(bcftools query -f '%CHROM %POS %REF %ALT [%GT]\n' $(cdir vcfnohdr)/genotypes.pre_imputation.vcf.gz) \
             <(bcftools query -f '%CHROM %POS %REF %ALT [%GT]\n' $(cdir vcf37)/genotypes.pre_imputation.vcf.gz); then
  echo "PASS header vcf without header definitions: lines added, same genotypes as vcf37"
else
  echo "FAIL header vcf without header definitions (log: $T/vcfnohdr.log)"; fail=1
fi
# BAM/CRAM calls include the PCA sites: more records than score sites
n_sites=$(zcat $W/bam37/TOY000001/input/score_sites.GRCh37.tsv.gz | wc -l)
n_called=$(bcftools index -n $(cdir bam37)/input.vcf.gz)
if (( n_called > n_sites )); then echo "PASS calls  bam37: $n_called sites called (score sites $n_sites + PCA sites)"
else echo "FAIL calls  bam37: $n_called sites called, score sites $n_sites (PCA sites missing)"; fail=1; fi
# Round 76: covered regions (gVCF records with DP >= MIN_DP, bcftools query) in the results of reads input
g=$(one "$W/bam37/inputs/input/gvcf_*/person.g.vcf.gz")
if cmp -s <(zcat $R/bam37/TOY000001/input/covered_regions.bed.gz) <(bcftools query -i 'FMT/DP>=10' -f '%CHROM\t%POS0\t%END\n' $g) \
   && [[ -s $R/fastq37/TOY000001/input/covered_regions.bed.gz && -s $R/cram37/TOY000001/input/covered_regions.bed.gz && ! -e $R/vcf37/TOY000001/input/covered_regions.bed.gz ]]; then
  echo "PASS cover  covered_regions.bed.gz for FASTQ/BAM/CRAM = gVCF records with DP >= 10; none for a VCF"
else
  echo "FAIL cover  covered_regions.bed.gz"; fail=1
fi
# CRAM stops: no index; compressed against another reference (same names, one base changed)
cp $T/person37.cram $T/noindex.cram
expect_stop cram_noindex "no index found next to it" bash $P/03_call_genotypes_from_bam.sh $T/x1.vcf.gz $FASTA_GRCh37 \
  $(cdir cram37)/call_sites.tsv.gz $T/g_x1 $T/noindex.cram
# Round 63: the index under another name is found (NAME.crai; or the only index in a
# folder holding only this CRAM), the genotypes are the same, and no file name is printed
for v in crai_short crai_other; do
  mkdir -p $T/$v && cp $T/person37.cram $T/$v/my_person_file.cram
  [[ $v == crai_short ]] && cp $T/person37.cram.crai $T/$v/my_person_file.crai
  [[ $v == crai_other ]] && cp $T/person37.cram.crai $T/$v/some_other_name.crai
  if bash $P/03_call_genotypes_from_bam.sh $T/$v.vcf.gz $FASTA_GRCh37 $(cdir cram37)/call_sites.tsv.gz \
       $T/g_$v $T/$v/my_person_file.cram > $T/$v.log 2>&1 \
     && diff <(bcftools query -f '%CHROM %POS %REF %ALT [%GT]\n' $(cdir cram37)/input.vcf.gz) \
             <(bcftools query -f '%CHROM %POS %REF %ALT [%GT]\n' $T/$v.vcf.gz) > /dev/null \
     && ! grep -q "my_person_file\|some_other_name" $T/$v.log; then
    echo "PASS cram   index found under another name ($v): same genotypes, no file name printed"
  else
    echo "FAIL cram   index under another name ($v) (log: $T/$v.log)"; fail=1
  fi
done
# Round 75: the gVCF called in small pieces (13 kb: 16 pieces per toy chromosome,
# 3 at a time) = one piece per chromosome: same genotypes at the sites, same variant
# records, every position covered once (no overlap or gap at the piece borders)
if GVCF_PIECE_MB=0.013 THREADS=3 bash $P/03_call_genotypes_from_bam.sh $T/pieces.vcf.gz $FASTA_GRCh37 $(cdir cram37)/call_sites.tsv.gz \
     $T/g_pieces $(one "$W/fastq37/inputs/input/align_*/aligned.bam") > $T/pieces.log 2>&1 \
   && grep -q "in 32 pieces of 0.013 Mb, 3 at a time" $T/pieces.log && grep -q "21 done (.*/32 pieces)" $T/pieces.log \
   && python3 - $(one "$W/bam37/inputs/input/gvcf_*/person.g.vcf.gz") $T/g_pieces/person.g.vcf.gz \
        $(cdir cram37)/input.vcf.gz $T/pieces.vcf.gz <<'EOF'
import subprocess, sys
whole, pieces, sites_whole, sites_pieces = sys.argv[1:]
def q(f, fmt):
    return subprocess.run(["bcftools", "query", "-f", fmt, f], capture_output=True, text=True, check=True).stdout.splitlines()
def cover(f):   # every position: by a 0/0 block (POS..END) or a variant record; overlaps found
    seen, dup = set(), 0
    for l in q(f, "%CHROM %POS %INFO/END %ALT\n"):
        c, p, e, alt = l.split()
        if alt != ".":              # a variant record (0/0 blocks have ALT ".")
            continue
        for x in range(int(p), int(e) + 1 if e != "." else int(p) + 1):
            dup += (c, x) in seen; seen.add((c, x))
    return seen, dup
var = lambda f: [l for l in q(f, "%CHROM %POS %REF %ALT [%GT]\n") if l.split()[3] != "."]
cw, dw = cover(whole); cp, dp = cover(pieces)
ok = (var(whole) == var(pieces) and cw == cp and dp == 0
      and q(sites_whole, "%CHROM %POS %REF %ALT [%GT]\n") == q(sites_pieces, "%CHROM %POS %REF %ALT [%GT]\n"))
print(f"variant records {len(var(whole))} vs {len(var(pieces))}; 0/0 positions {len(cw)} vs {len(cp)}, overlaps {dp}", file=sys.stderr)
sys.exit(0 if ok else 1)
EOF
then
  echo "PASS pieces gVCF in 32 pieces, 3 at a time = one piece per chromosome (genotypes, variant records, 0/0 positions)"
else
  echo "FAIL pieces gVCF in pieces differs from whole chromosomes (log: $T/pieces.log)"; fail=1
fi
expect_stop pieces_bad "GVCF_PIECE_MB='0'" env GVCF_PIECE_MB=0 bash $P/03_call_genotypes_from_bam.sh $T/x3.vcf.gz $FASTA_GRCh37 \
  $(cdir cram37)/call_sites.tsv.gz $T/g_x3 $(one "$W/fastq37/inputs/input/align_*/aligned.bam")
# two CRAMs and one index in a folder: the index is not taken (it could be the other's)
mkdir -p $T/crai_two && cp $T/person37.cram $T/crai_two/a.cram && cp $T/person37.cram $T/crai_two/b.cram && cp $T/person37.cram.crai $T/crai_two/x.crai
expect_stop cram_two "no index found next to it" bash $P/03_call_genotypes_from_bam.sh $T/x2.vcf.gz $FASTA_GRCh37 \
  $(cdir cram37)/call_sites.tsv.gz $T/g_x2 $T/crai_two/a.cram
# CRAM made with another FASTA (one base changed at a call site): read with its own
# reference by checksum (a local registry stands in for EBI), the differing site left
# out and listed, every other genotype the same as from the BAM
CS=$(cdir cram37)/call_sites.tsv.gz
read oc op oal < <(zcat $CS | sed -n 5p)
python3 - $FASTA_GRCh37 $T/other37.fasta $oc $op $T/registry <<'EOF'
import hashlib, os, sys
fa, out, c, p, reg = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5]
seqs, order, cur = {}, [], None
for l in open(fa):
    l = l.rstrip()
    if l.startswith(">"): cur = l[1:].split()[0]; order.append(cur); seqs[cur] = []
    else: seqs[cur].append(l)
seqs = {k: "".join(v) for k, v in seqs.items()}
s = list(seqs[c]); s[p - 1] = "A" if s[p - 1].upper() != "A" else "C"; seqs[c] = "".join(s)
os.makedirs(reg, exist_ok=True)
with open(out, "w") as f:
    for k in order:
        q = seqs[k]; f.write(f">{k}\n" + "\n".join(q[i:i + 60] for i in range(0, len(q), 60)) + "\n")
        open(os.path.join(reg, hashlib.md5(q.upper().encode()).hexdigest()), "wb").write(q.upper().encode())
EOF
samtools faidx $T/other37.fasta
samtools view -C -T $T/other37.fasta -o $T/other37.cram $(one "$W/fastq37/inputs/input/align_*/aligned.bam") && samtools index $T/other37.cram
# the registry is served over http, as EBI's is: sequences fetched once into the cache
(cd $T/registry && exec python3 -m http.server 8897 > $T/registry_http.log 2>&1) & http_pid=$!
sleep 1
if CRAM_REF_PATH="http://127.0.0.1:8897/%s" CRAM_REF_CACHE=$T/cram_cache bash $P/03_call_genotypes_from_bam.sh $T/other.vcf.gz \
     $FASTA_GRCh37 $CS $T/g_other $T/other37.cram > $T/cram_otherref.log 2>&1 \
   && grep -q "made with another FASTA" $T/cram_otherref.log \
   && [[ $(tail -n +2 $T/other.vcf.gz.reference_differences.tsv | cut -f1,2) == "$oc"$'\t'"$op" ]] \
   && diff <(bcftools query -f '%CHROM %POS %REF %ALT [%GT]\n' $(cdir cram37)/input.vcf.gz | grep -v "^$oc $op ") \
           <(bcftools query -f '%CHROM %POS %REF %ALT [%GT]\n' $T/other.vcf.gz) > /dev/null; then
  echo "PASS cram   made with another FASTA: read by checksum, 1 differing site left out, all other genotypes as from the BAM"
else
  echo "FAIL cram   made with another FASTA (log: $T/cram_otherref.log)"; fail=1
fi
# second read (another gVCF folder: the reads are read again): every sequence comes
# from the cache (nothing fetched again)
n_get=$(grep -c '"GET' $T/registry_http.log)
CRAM_REF_PATH="http://127.0.0.1:8897/%s" CRAM_REF_CACHE=$T/cram_cache bash $P/03_call_genotypes_from_bam.sh $T/other2.vcf.gz \
  $FASTA_GRCh37 $CS $T/g_other2 $T/other37.cram > $T/cram_otherref2.log 2>&1
if [[ $(grep -c '"GET' $T/registry_http.log) == "$n_get" ]] && ! grep -q fetching $T/cram_otherref2.log \
   && grep -q "whole-genome gVCF: calling" $T/cram_otherref2.log \
   && diff <(bcftools query -f '%CHROM %POS %REF %ALT [%GT]\n' $T/other.vcf.gz) <(bcftools query -f '%CHROM %POS %REF %ALT [%GT]\n' $T/other2.vcf.gz) > /dev/null; then
  echo "PASS cram   reference sequences fetched once ($n_get downloads), second read from the cache, same genotypes"
else
  echo "FAIL cram   cache not reused (log: $T/cram_otherref2.log)"; fail=1
fi
# Round 66: the whole-genome gVCF is made once: a second call with the same folder
# reads no reads (the gVCF is reused), and the differing site is still left out
CRAM_REF_PATH="http://127.0.0.1:8897/%s" CRAM_REF_CACHE=$T/cram_cache bash $P/03_call_genotypes_from_bam.sh $T/other4.vcf.gz \
  $FASTA_GRCh37 $CS $T/g_other $T/other37.cram > $T/cram_otherref4.log 2>&1
if grep -q "whole-genome gVCF: already made for these files, reused" $T/cram_otherref4.log \
   && ! grep -q "whole-genome gVCF: calling" $T/cram_otherref4.log \
   && [[ $(tail -n +2 $T/other4.vcf.gz.reference_differences.tsv | cut -f1,2) == "$oc"$'\t'"$op" ]] \
   && diff <(bcftools query -f '%CHROM %POS %REF %ALT [%GT]\n' $T/other.vcf.gz) <(bcftools query -f '%CHROM %POS %REF %ALT [%GT]\n' $T/other4.vcf.gz) > /dev/null; then
  echo "PASS gvcf   whole-genome gVCF reused (reads not read again), differing site still left out, same genotypes"
else
  echo "FAIL gvcf   whole-genome gVCF not reused (log: $T/cram_otherref4.log)"; fail=1
fi
# the same CRAM (made with another FASTA) with its index under another name: samtools
# reads it through that index (##idx##), same genotypes, no file name printed
mkdir -p $T/crai_otherref && cp $T/other37.cram $T/crai_otherref/my_person_file.cram && cp $T/other37.cram.crai $T/crai_otherref/my_person_file.crai
if CRAM_REF_PATH="http://127.0.0.1:8897/%s" CRAM_REF_CACHE=$T/cram_cache bash $P/03_call_genotypes_from_bam.sh $T/other3.vcf.gz \
     $FASTA_GRCh37 $CS $T/g_other3 $T/crai_otherref/my_person_file.cram > $T/cram_otherref3.log 2>&1 \
   && diff <(bcftools query -f '%CHROM %POS %REF %ALT [%GT]\n' $T/other.vcf.gz) <(bcftools query -f '%CHROM %POS %REF %ALT [%GT]\n' $T/other3.vcf.gz) > /dev/null \
   && ! grep -q "my_person_file" $T/cram_otherref3.log; then
  echo "PASS cram   made with another FASTA, index under another name: same genotypes, no file name printed"
else
  echo "FAIL cram   made with another FASTA, index under another name (log: $T/cram_otherref3.log)"; fail=1
fi
kill $http_pid 2>/dev/null

# ---- Round 66: gVCF input ----
# (1) the gVCF the bam37 run made (bcftools style: 0/0 blocks with ALT ".")
cp $(one "$W/bam37/inputs/input/gvcf_*/person.g.vcf.gz") $T/person37.g.vcf.gz
run gvcf37       -- $T/person37.g.vcf.gz
# (2) GATK style, from the bam38 run's gVCF: ALT <NON_REF> on every record, another
#     sample name, chromosomes named 21/22 (the GRCh38 FASTA has chr21/chr22), and the
#     0/0 block over one score site removed (as if it had no reads: it must be missing)
read nc np < <(zcat $(cdir bam38)/call_sites.tsv.gz | sed -n 7p | cut -f1,2)
python3 - $(one "$W/bam38/inputs/input/gvcf_*/person.g.vcf.gz") $T/lab_gatk38.g.vcf "$nc" "$np" <<'EOF'
import gzip, sys
src, out, nc, np_ = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
with gzip.open(src, "rt") as fi, open(out, "w") as fo:
    for l in fi:
        if l.startswith("##ALT"):
            fo.write('##ALT=<ID=NON_REF,Description="Represents any possible alternative allele not already represented at this location by REF and ALT">\n'); continue
        if l.startswith("##contig=<ID=chr"):
            fo.write(l.replace("ID=chr", "ID=")); continue
        if l.startswith("#CHROM"):
            f = l.rstrip("\n").split("\t"); f[9] = "LAB_SAMPLE_7"; fo.write("\t".join(f) + "\n"); continue
        if l.startswith("#"):
            fo.write(l); continue
        f = l.rstrip("\n").split("\t")
        end = int(f[7].split("END=")[1].split(";")[0]) if "END=" in f[7] else int(f[1])
        if f[0] == nc and int(f[1]) <= np_ <= end:
            continue                      # no reads over this site
        f[0] = f[0].replace("chr", "")
        f[4] = "<NON_REF>" if f[4] == "." else f[4] + ",<NON_REF>"
        if "AD" in f[8].split(":"):       # GATK writes AD and PL for <NON_REF> too: dropped here
            kv = [(k, v) for k, v in zip(f[8].split(":"), f[9].split(":")) if k not in ("AD", "PL")]
            f[8] = ":".join(k for k, _ in kv); f[9] = ":".join(v for _, v in kv)
        fo.write("\t".join(f) + "\n")
EOF
bgzip -f $T/lab_gatk38.g.vcf && tabix -f -p vcf $T/lab_gatk38.g.vcf.gz
run gvcfgatk38   -- $T/lab_gatk38.g.vcf.gz
G1=$(cdir bam38)/input.vcf.gz G2=$(cdir gvcfgatk38)/input.vcf.gz
if [[ -s $G2 ]] && grep -q "input: gvcf" $T/gvcfgatk38.log \
   && [[ $(bcftools query -i 'GT="mis"' -f '%CHROM:%POS\n' $G2) == "$nc:$np" ]] \
   && diff <(bcftools query -e "CHROM==\"$nc\" && POS==$np" -f '%CHROM %POS %REF %ALT [%GT]\n' $G1) \
           <(bcftools query -e "CHROM==\"$nc\" && POS==$np" -f '%CHROM %POS %REF %ALT [%GT]\n' $G2) > /dev/null; then
  echo "PASS gvcf   GATK-style gVCF (<NON_REF>, 21 vs chr21): same genotypes as from the reads; the site with no block is missing"
else
  echo "FAIL gvcf   GATK-style gVCF (log: $T/gvcfgatk38.log)"; fail=1
fi
# (3) the joined gVCF is reused when the cleaning is made again (e.g. another PRS)
rm -rf "$(cdir gvcf37)"
bash $P/run_pipeline.sh gvcf37 input $T/person37.g.vcf.gz > $T/gvcf37_again.log 2>&1 || true
if grep -q "gVCF: already joined for these files, reused" $T/gvcf37_again.log \
   && [[ -s $(cdir gvcf37)/genotypes.pre_imputation.vcf.gz ]]; then
  echo "PASS gvcf   joined gVCF reused for a new cleaning"
else
  echo "FAIL gvcf   joined gVCF not reused (log: $T/gvcf37_again.log)"; fail=1
fi
# (4) a gVCF and a plain VCF together: stop
expect_stop gvcf_mixed "upload gVCFs or VCFs, not both" bash $P/run_pipeline.sh gvcf_mixed input $T/person37.g.vcf.gz $X/split_chr22.vcf.gz

# Round 63: the input file names never appear on the screen (the run and PRS logs hold
# exactly what was printed)
# (bam37's input is the FASTQ run's aligned.bam, so that name is checked in bam37's log only)
leak=$( { grep -l -E 'person_array_GRCh37|split_chr21|person\.bed|person_R1|person37\.cram|other37\.cram' \
            $T/vcf37.log $T/vcfsplit.log $T/plink37.log $T/fastq37.log $T/bam37.log $T/cram37.log \
            $T/cram_otherref.log $T/cram_otherref2.log $T/cram_otherref4.log; grep -l 'aligned\.bam' $T/bam37.log;
          grep -l -E 'person37\.g\.vcf|lab_gatk38|LAB_SAMPLE_7' $T/gvcf37.log $T/gvcfgatk38.log $T/gvcf37_again.log; } 2>/dev/null || true)
if [[ -z $leak ]]; then
  echo "PASS names  no input file name printed (vcf, split vcf, plink, fastq, bam, cram, cram with another FASTA, gVCF)"
else
  echo "FAIL names  an input file name is printed in: $leak"; fail=1
fi

# INPUT_BUILD: the user's build is used and recorded; a wrong one gives a warning
run plink37_userbuild INPUT_BUILD=GRCh37 -- $X/plink/person.bed
if python3 -c "import json,sys; d=json.load(open('$R/plink37_userbuild/TOY000001/input/input_info.json')); sys.exit(0 if d['build']=='GRCh37' and d['build_source'].startswith('set by user') else 1)"; then
  echo "PASS build  plink37_userbuild (INPUT_BUILD used and recorded)"
else
  echo "FAIL build  plink37_userbuild"; fail=1
fi
env INPUT_BUILD=GRCh38 bash $P/run_pipeline.sh vcf37_wrongbuild input $X/person_array_GRCh37.vcf > "$T/vcf37_wrongbuild.log" 2>&1 || true
if grep -q "build set by user to GRCh38, but the automatic check says GRCh37" "$T/vcf37_wrongbuild.log"; then
  echo "PASS warn   vcf37_wrongbuild (wrong INPUT_BUILD flagged)"
else
  echo "FAIL warn   vcf37_wrongbuild (no warning, see $T/vcf37_wrongbuild.log)"; fail=1
fi

# runs that must stop with a clear message
expect_stop fastq_nobuild "FASTQ_ALIGN_BUILD is not set" bash $P/run_pipeline.sh fastq_nobuild input $X/person_R1.fastq.gz
# Round 57: a cleaning made with the other DROP_AMBIGUOUS is not reused; Round 71: it is
# made in its own folder next to the first, which stays as it was
c_no=$(cdir vcf37); m_no=$(md5sum < "$c_no/genotypes.pre_imputation.vcf.gz")
if env DROP_AMBIGUOUS=yes bash $P/run_pipeline.sh vcf37 input $X/person_array_GRCh37.vcf > $T/vcf37_dropamb.log 2>&1 \
   && [[ $(cdir vcf37) != "$c_no" ]] && [[ $(md5sum < "$c_no/genotypes.pre_imputation.vcf.gz") == "$m_no" ]] \
   && ! grep -q "already done for this file" $T/vcf37_dropamb.log; then
  echo "PASS clean  DROP_AMBIGUOUS=yes: a cleaning of its own, the first one kept"
else
  echo "FAIL clean  DROP_AMBIGUOUS=yes (log: $T/vcf37_dropamb.log)"; fail=1
fi
bash $P/run_pipeline.sh vcf37 input $X/person_array_GRCh37.vcf > $T/vcf37_back.log 2>&1 || { echo "FAIL run   vcf37 again"; fail=1; }
expect_stop no_prs_id "PRS_ID is not set" env PRS_ID= bash $P/run_pipeline.sh no_prs_id input $X/person_array_GRCh38.vcf
expect_stop two_files "more than one file matches" env WEIGHTS_DIR=$T/fx/weights_dup bash $P/run_pipeline.sh two_files input $X/person_array_GRCh38.vcf
expect_stop no_columns "weight file has no column" env PRS_ID=mycustom bash $P/run_pipeline.sh no_columns input $X/person_array_GRCh38.vcf
sed 's/PERSON1$/PERSON2/' $X/person_array_GRCh38.vcf | bgzip > $X/second.vcf.gz; tabix -f -p vcf $X/second.vcf.gz
bgzip -kf $X/person_array_GRCh38.vcf; tabix -f -p vcf $X/person_array_GRCh38.vcf.gz
bcftools merge $X/person_array_GRCh38.vcf.gz $X/second.vcf.gz -Oz -o $X/two_people.vcf.gz
expect_stop two_people "upload one person per run" bash $P/run_pipeline.sh two_people input $X/two_people.vcf.gz

python3 - "$T" "$SHIFT" <<'EOF' || fail=1
import glob, json, subprocess, sys
T, SHIFT = sys.argv[1], int(sys.argv[2])
truth = {}
for l in open(f"{T}/fx/person/truth_genotypes.tsv").readlines()[1:]:
    c, p, r, a, d = l.split(); truth[(c, int(p))] = (r, a, int(d))
indel = tuple(open(f"{T}/fx/person/indel_site.txt").read().split())
indel = (indel[0], int(indel[1]))
bad_any = False
jobs = ("vcf37", "vcfsplit", "plink37", "vcf38", "plink38", "vcf38_lift", "fastq37", "bam37", "cram37", "fastq38", "bam38", "gvcf37", "gvcfgatk38")
expect_build = {"vcf37": "GRCh37", "vcfsplit": "GRCh37", "plink37": "GRCh37", "fastq37": "GRCh37",
                "bam37": "GRCh37", "cram37": "GRCh37", "vcf38": "GRCh38", "plink38": "GRCh38", "vcf38_lift": "GRCh38", "fastq38": "GRCh38", "bam38": "GRCh38",
                "gvcf37": "GRCh37", "gvcfgatk38": "GRCh38"}
reads = ("fastq", "bam", "cram", "gvcf")   # genotypes from reads (a gVCF too): per-PRS cleaning, no insertion in the toy reads
summary = {}
for job in jobs:
    res = f"{T}/app/data/results/{job}/TOY000001/input"
    clean = open(f"{T}/app/data/work/{job}/TOY000001/input/out/clean_dir").read().strip()
    try:
        out = subprocess.run(["bcftools", "query", "-f", "%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n",
                              f"{clean}/genotypes.pre_imputation.vcf.gz"],
                             capture_output=True, text=True, check=True).stdout
    except Exception:
        print(f"FAIL truth  {job}: no output"); bad_any = True; continue
    build = expect_build[job]
    shift = SHIFT if build == "GRCh38" else 0
    ok = bad = 0
    indel_seen = False
    for l in out.splitlines():
        c, p, r, a, g = l.split()
        key = (c.replace("chr", ""), int(p) - shift)
        if len(r) != len(a):          # the insertion (cleaning may left-align it)
            indel_seen = True
            if job.startswith(reads):
                continue    # the insertion is not in the toy reads
            key = indel
            r, a = truth[key][0], truth[key][1]   # alleles may be written differently after left-aligning
        tr = truth.get(key, (r, a, 0))   # a site with no truth entry: the reads carry the genome base (0/0)
        if g in ("./.", "."):
            continue                      # missing (gvcfgatk38: the site whose block was removed)
        d = sum(int(x) for x in g.replace("|", "/").split("/"))
        good = (r, a) == (tr[0], tr[1]) and d == tr[2]
        ok += good; bad += not good
    cov = json.load(open(f"{res}/coverage_report.json"))
    summary[job] = cov["stages"]
    chrom_ok = all(l.split()[0].startswith("chr") == (build == "GRCh38") for l in out.splitlines())
    indel_ok = indel_seen or job.startswith(reads)
    status = "PASS" if bad == 0 and ok > 0 and chrom_ok and indel_ok else "FAIL"
    print(f"{status} truth  {job} ({build}): {ok} correct, {bad} wrong"
          + ("" if chrom_ok else ", WRONG chromosome naming")
          + ("" if indel_ok else ", INDEL LOST in cleaning"))
    bad_any |= status == "FAIL"
# same person, same weights: both builds and the lifted weights must give the same coverage
for a, b in (("vcf37", "vcf38"), ("vcf38", "vcf38_lift"), ("fastq37", "fastq38")):
    same = summary.get(a) == summary.get(b)
    print(f"{'PASS' if same else 'FAIL'} same   {a} vs {b}: coverage {'identical' if same else 'DIFFERS'}")
    bad_any |= not same
sys.exit(1 if bad_any else 0)
EOF

# ---------------- PRS step ----------------
prs() {   # prs CASE [VAR=VALUE ...]
  local c=$1; shift
  local x="$c$*"; local lf="$T/prs_${x//\//_}.log"   # "/" from paths in settings -> "_"
  if env "$@" bash $P/12_score_prs.sh "$c" input > "$lf" 2>&1; then
    echo "PASS prs    $c $*"
  else
    echo "FAIL prs    $c $* (log: $lf)"; fail=1
  fi
}
prs vcf37
prs plink38
# Round 78: match rate = used / every weight-file variant (toy: 106 of 364 = 29.1%):
# below MATCH_WARN 0.75 a note in the results; below MATCH_STOP the run stops
if python3 -c 'import json, sys
r = json.load(open(sys.argv[1]))
sys.exit(not any(n.startswith("Match rate 29.1% (106 of 364 score variants with a genotype) is below 75%") for n in r["notes"]))' \
   $R/vcf37/TOY000001/input/prs/prs_result.json && grep -q "WARNING: match rate 29.1%" $T/prs_vcf37.log; then
  echo "PASS match  warning below MATCH_WARN (note in prs_result.json and log)"
else
  echo "FAIL match  no match-rate warning"; fail=1
fi
expect_stop match_stop "match rate 29.1% (106 of 364 score variants with a genotype) is below MATCH_STOP (0.5): run stopped" \
  env MATCH_STOP=0.5 RUN_TAG=mstop bash $P/12_score_prs.sh vcf37 input

# variants-only input: the GRCh38 array person without any 0/0, plus one record
# at a score site with a REF that does not match the genome (cleaning removes it;
# the fill must NOT turn it into 0/0)
python3 - $X/person_array_GRCh38.vcf $T/fx/prs_weights/TOY000001_hmPOS_GRCh38.txt.gz \
  $T/fx/genome/toy_GRCh38.fasta $X/variants_only.vcf $T/vo_badsite.txt $X/truth_genotypes.tsv "$SHIFT" <<'EOF'
import gzip, subprocess, sys
vcf, weights, fasta, out, badf, truthf, shift = sys.argv[1:]
truth = {}
for l in open(truthf).readlines()[1:]:
    c, p, r, a, d = l.split(); truth[(c, int(p))] = int(d)
def dose(l):   # true alt dosage of an array record (records can have REF/ALT swapped)
    f = l.split("\t")
    return truth[(f[0].replace("chr", ""), int(f[1]) - int(shift))]
lines = open(vcf).read().splitlines()
present = {(l.split("\t")[0], l.split("\t")[1]) for l in lines if not l.startswith("#")}
rows = [l.split("\t") for l in gzip.open(weights, "rt") if not l.startswith(("#", "rsID"))]
site = next((r[8], r[9]) for r in rows if r[9] and len(r[3]) == 1 and ("chr" + r[8], r[9]) not in present)
c, p = site
g = subprocess.run(["samtools", "faidx", fasta, f"chr{c}:{p}-{int(p) + 1}"], capture_output=True, text=True).stdout.split("\n")[1]
bad_ref = "".join("A" if b != "A" else "C" for b in g)     # 2 bases, both differ from the genome
body = [l for l in lines if not l.startswith("#") and dose(l) > 0]   # no person is 0/0 anywhere
body.append(f"chr{c}\t{p}\t.\t{bad_ref}\t{bad_ref[0]}\t.\tPASS\t.\tGT\t0/1")
body.sort(key=lambda l: (l.split("\t")[0], int(l.split("\t")[1])))
open(out, "w").write("\n".join([l for l in lines if l.startswith("#")] + body) + "\n")
open(badf, "w").write(f"{c}\t{p}\n")
EOF
run vonly -- $X/variants_only.vcf
prs vonly
prs vonly FILL_HOM_REF=no
python3 - "$T" "$SHIFT" <<'EOF' || fail=1
import json, os, subprocess, sys
T, SHIFT = sys.argv[1], int(sys.argv[2])
R = f"{T}/app/data/results/vonly/TOY000001/input"
W = f"{T}/app/data/work/vonly/TOY000001/input"
ok = True
for run in ("prs_fill", "prs_nofill"):
    files = sorted(os.listdir(f"{R}/{run}")) if os.path.isdir(f"{R}/{run}") else []
    good = files == ["match_summary.csv", "pca_plot.png", "pca_plot.tsv", "prs_result.json",
                     "reference_scores_by_method.tsv", "score_file.tsv"]
    print(f"{'PASS' if good else 'FAIL'} vonly   results/{run}: {files}")
    ok &= good
fill = json.load(open(f"{W}/prs_fill/fill_score.json"))
good = fill["in_original_but_removed_by_cleaning_not_filled"] >= 1
print(f"{'PASS' if good else 'FAIL'} vonly   site removed by cleaning is not filled ({fill})")
ok &= good
c, p = open(f"{T}/vo_badsite.txt").read().split()
q = subprocess.run(["bcftools", "query", "-r", f"chr{c}:{p}", "-f", "%POS\n", f"{W}/prs_fill/person_score.vcf.gz"],
                   capture_output=True, text=True).stdout.strip()
print(f"{'PASS' if q == '' else 'FAIL'} vonly   no 0/0 written at chr{c}:{p}")
ok &= q == ""
# the 0/0 records removed from the input must come back as 0/0 (truth = 0)
truth = {}
for l in open(f"{T}/fx/person/truth_genotypes.tsv").readlines()[1:]:
    cc, pp, r, a, d = l.split(); truth[(cc, int(pp))] = int(d)
array = [l.split("\t") for l in open(f"{T}/fx/person/person_array_GRCh38.vcf") if not l.startswith("#")]
homref = {(l[0].replace("chr", ""), int(l[1]) - SHIFT) for l in array
          if truth[(l[0].replace("chr", ""), int(l[1]) - SHIFT)] == 0}
out = subprocess.run(["bcftools", "query", "-f", "%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n", f"{W}/prs_fill/person_score.vcf.gz"],
                     capture_output=True, text=True).stdout
back = wrong = 0
for l in out.splitlines():
    cc, pp, r, a, g = l.split()
    key = (cc.replace("chr", ""), int(pp) - SHIFT)
    if key in homref:
        back += 1
        wrong += g != "0/0"
good = back > 0 and wrong == 0
print(f"{'PASS' if good else 'FAIL'} vonly   removed 0/0 score sites filled back as 0/0: {back}, wrong: {wrong}")
ok &= good
note = json.load(open(f"{R}/prs_nofill/prs_result.json"))["notes"]
print(f"{'PASS' if note else 'FAIL'} vonly   no-fill result carries the PCA bias note")
ok &= bool(note)
sys.exit(0 if ok else 1)
EOF

# WGS or exome before the fill (Round 53)
# (a) real thresholds: the toy file is far too small for WGS -> exome -> stop without CAPTURE_BED
expect_stop seq_exome "0/0 fill needs WGS" env SEQTYPE_WGS_MIN_VARIANTS=1000000 SEQTYPE_EXOME_MAX_VARIANTS=300000 \
  bash $P/12_score_prs.sh vonly input
grep -q "is exome" $T/seq_exome.log && echo "PASS seq     small file judged exome" || { echo "FAIL seq     small file not judged exome"; fail=1; }
# (b) header says exome (count says WGS with the test thresholds) -> unclear -> stop
{ head -1 $X/variants_only.vcf; echo "##source=GATK HaplotypeCaller on exome capture (targets v7)"; tail -n +2 $X/variants_only.vcf; } > $T/vo_exomehdr.vcf
run vo_exomehdr -- $T/vo_exomehdr.vcf
expect_stop seq_header "0/0 fill needs WGS" bash $P/12_score_prs.sh vo_exomehdr input
grep -q "header says: exome" $T/seq_header.log && echo "PASS seq     exome header read" || { echo "FAIL seq     exome header not read"; fail=1; }
# (c) exome with CAPTURE_BED (chr21 only, written without "chr"): fill only inside it
printf '21\t0\t300000\n' > $T/capture.bed
prs vonly SEQTYPE_WGS_MIN_VARIANTS=1000000 SEQTYPE_EXOME_MAX_VARIANTS=300000 CAPTURE_BED=$T/capture.bed RUN_TAG=cap
python3 - "$T" <<'EOF' || fail=1
import json, subprocess, sys
T = sys.argv[1]
w = f"{T}/app/data/work/vonly/TOY000001/input/prs_fill_cap"
fill = json.load(open(f"{w}/fill_score.json"))
gts = subprocess.run(["bcftools", "query", "-f", "%CHROM\t[%GT]\n", f"{w}/person_score.vcf.gz"],
                     capture_output=True, text=True, check=True).stdout.split("\n")
chr22_homref = sum(1 for l in gts if l.startswith("chr22\t") and l.endswith("0/0"))
res = json.load(open(f"{T}/app/data/results/vonly/TOY000001/input/prs_fill_cap/prs_result.json"))
note = any("capture" in n for n in res["notes"])
good = fill.get("outside_capture_not_filled", 0) > 0 and fill["filled_0/0"] > 0 and chr22_homref == 0 and note
print(f"{'PASS' if good else 'FAIL'} seq     CAPTURE_BED: filled {fill['filled_0/0']} inside, "
      f"{fill.get('outside_capture_not_filled')} outside not filled, 0/0 on chr22: {chr22_homref}, note: {note}")
sys.exit(0 if good else 1)
EOF

# Round 79: the same capture regions as a bgzipped BED (.bed.gz): same fill and score
bgzip -c $T/capture.bed > $T/capture.bed.gz
prs vonly SEQTYPE_WGS_MIN_VARIANTS=1000000 SEQTYPE_EXOME_MAX_VARIANTS=300000 CAPTURE_BED=$T/capture.bed.gz RUN_TAG=capgz
if cmp -s $W/vonly/TOY000001/input/prs_fill_cap/capture.bed $W/vonly/TOY000001/input/prs_fill_capgz/capture.bed \
   && cmp -s <(bcftools query -f '%CHROM %POS [%GT]\n' $W/vonly/TOY000001/input/prs_fill_cap/person_score.vcf.gz) \
             <(bcftools query -f '%CHROM %POS [%GT]\n' $W/vonly/TOY000001/input/prs_fill_capgz/person_score.vcf.gz); then
  echo "PASS seq     CAPTURE_BED as .bed.gz: same regions and genotypes as the plain BED"
else
  echo "FAIL seq     CAPTURE_BED as .bed.gz"; fail=1
fi

# a variants-only file that still has ONE 0/0 record (like the case001 VCF):
# auto does not fill it (prs); FILL_HOM_REF=yes fills it and gives the same score
# as the 0/0-free file filled with auto
python3 - $X/variants_only.vcf $X/truth_genotypes.tsv "$SHIFT" $X/vo_one_homref.vcf <<'EOF'
import sys
vcf, truthf, shift, out = sys.argv[1:]
truth = {}
for l in open(truthf).readlines()[1:]:
    c, p, r, a, d = l.split(); truth[(c, int(p))] = (r, a, int(d))
array = [l for l in open(vcf.replace("variants_only.vcf", "person_array_GRCh38.vcf")) if not l.startswith("#")]
rec = next(l for l in array if l.rstrip().endswith("0/0") and truth[(l.split()[0].replace("chr", ""), int(l.split()[1]) - int(shift))][:2] == tuple(l.split()[3:5]))
lines = open(vcf).read().splitlines()
body = [l for l in lines if not l.startswith("#")] + [rec.rstrip("\n")]
body.sort(key=lambda l: (l.split("\t")[0], int(l.split("\t")[1])))
open(out, "w").write("\n".join([l for l in lines if l.startswith("#")] + body) + "\n")
EOF
run vo_homref -- $X/vo_one_homref.vcf
prs vo_homref
prs vo_homref FILL_HOM_REF=yes
python3 - "$T" <<'EOF' || fail=1
import json, os, sys
T = sys.argv[1]
R = f"{T}/app/data/results"
auto_run = sorted(os.listdir(f"{R}/vo_homref/TOY000001/input"))
a = json.load(open(f"{R}/vo_homref/TOY000001/input/prs_fill/prs_result.json"))
b = json.load(open(f"{R}/vonly/TOY000001/input/prs_fill/prs_result.json"))
# same person after the fill: every score, z and percentile identical (the second run
# used the PCA reference part made by the first)
same = all(abs(a["tools"][t]["methods"][m][k] - b["tools"][t]["methods"][m][k]) < 1e-12
           for t in a["tools"] for m in a["tools"][t]["methods"] for k in ("person_raw_score", "z", "percentile_rank"))
reused = "PCA reference part for GRCh38: reused" in open(f"{T}/prs_vo_homrefFILL_HOM_REF=yes.log").read()
good = "prs" in auto_run and "prs_fill" in auto_run and same and reused
print(f"{'PASS' if good else 'FAIL'} fill    file with one 0/0: auto -> prs, FILL_HOM_REF=yes -> prs_fill, same scores/z/percentiles "
      f"as the 0/0-free file filled, PCA reference part reused: {reused} ({auto_run})")
sys.exit(0 if good else 1)
EOF

# one missing genotype at a score site: the person's score leaves it out (both tools agree)
python3 - $X/person_array_GRCh38.vcf $T/fx/prs_weights/TOY000001_hmPOS_GRCh38.txt.gz $X/missing_one.vcf <<'EOF'
import gzip, sys
vcf, weights, out = sys.argv[1:]
score = {("chr" + r.split("\t")[8], r.split("\t")[9]) for r in gzip.open(weights, "rt") if not r.startswith(("#", "rsID"))}
lines, done = [], False
for l in open(vcf).read().splitlines():
    f = l.split("\t")
    if not done and not l.startswith("#") and (f[0], f[1]) in score and f[9] in ("0/1", "1/1"):
        f[9] = "./."; done = True
    lines.append("\t".join(f))
# the person also carries the three 600-letter insertions
longs = [l.split() for l in open(out.replace("missing_one.vcf", "../refpop/long_GRCh38.txt"))]
body = [l for l in lines if not l.startswith("#")] + [f"chr{c.replace('chr', '')}\t{p}\t.\t{b}\t{b + 'A' * 600}\t.\tPASS\t.\tGT\t0/1" for c, p, b in longs]
body.sort(key=lambda l: (l.split("\t")[0], int(l.split("\t")[1])))
open(out, "w").write("\n".join([l for l in lines if l.startswith("#")] + body) + "\n")
EOF
run missing1 -- $X/missing_one.vcf
prs missing1
# Round 80: the match rate counts only variants with a genotype: missing1 has one ./.
# among its 106 used variants -> 105 of 364
if python3 -c 'import json, sys
c = json.load(open(sys.argv[1]))
sys.exit(not (c["used"] == 106 and c["used_missing_genotype_scored_from_frequency"] == 1
              and c["used_with_genotype"] == 105 and abs(c["match_rate"] - 105 / 364) < 1e-9))' \
   $W/missing1/TOY000001/input/prs/score_used_counts.json; then
  echo "PASS match  a ./. does not count in the match rate (105 of 364)"
else
  echo "FAIL match  ./. counted in the match rate"; fail=1
fi

# raw scores: plink2 = PRSice-2 = hand calculation from the true genotypes
python3 - "$T" "$SHIFT" <<'EOF' || fail=1
import json, sys
T, SHIFT = sys.argv[1], int(sys.argv[2])
truth = {}
for l in open(f"{T}/fx/person/truth_genotypes.tsv").readlines()[1:]:
    c, p, r, a, d = l.split(); truth[(c, int(p))] = (r, a, int(d))
indel = tuple(open(f"{T}/fx/person/indel_site.txt").read().split())
indel = (indel[0], int(indel[1]))
ok = True
for job, run, shift in (("vcf37", "prs", 0), ("plink38", "prs", SHIFT), ("missing1", "prs", SHIFT)):
    d = f"{T}/app/data/results/{job}/TOY000001/input/{run}"
    res = json.load(open(f"{d}/prs_result.json"))
    rows = [l.split("\t") for l in open(f"{d}/score_file.tsv").read().splitlines()[1:]]
    tot, n, has_indel = 0.0, 0, False
    wd = f"{T}/app/data/work/{job}/TOY000001/input/{run}"
    called = {l.strip() for l in open(f"{wd}/person_called.snplist")}
    fl = [l.split() for l in open(f"{wd}/freq_ALL.afreq")]
    h = [x.lstrip("#") for x in fl[0]]
    freq = {d["ID"]: (d["ALT"], float(d["ALT_FREQS"])) for d in (dict(zip(h, f)) for f in fl[1:])}
    n_imputed = 0
    for vid, a1, a2, beta, _ in rows:
        if vid not in called:   # Round 61: scored with the ALL set's allele frequency (pgsc_calc)
            alt, af = freq[vid]
            tot += 2 * (af if a1 == alt else 1 - af) * float(beta); n += 1; n_imputed += 1
            continue
        c, p, x, y = vid.split(":")
        is_indel = len(x) != len(y)
        has_indel |= is_indel
        if is_indel:              # alleles/position after left-aligning: effect allele = the longer one here
            r, a, dose = truth[indel]
            a = max(x, y, key=len) if len(a) > len(r) else min(x, y, key=len)
        else:
            r, a, dose = truth[(c, int(p) - shift)]
        tot += (dose if a1 == a else 2 - dose) * float(beta); n += 1
    hand = tot / (2 * n)
    pl = res["tools"]["plink2"]["methods"]["FullAdj_Global"]["person_raw_score"]
    pr = res["tools"]["prsice2"]["methods"]["FullAdj_Global"]["person_raw_score"]
    good = abs(pl - hand) < 1e-6 and abs(pr - hand) < 1e-6 and all(res["tools_agree_on_person_raw_score"].values())
    extra = ""
    if job == "missing1":
        miss = res["variants"]["selection"]["used_missing_genotype_scored_from_frequency"]
        good &= miss == 1 and n_imputed == 1
        extra = f", missing genotype scored from the reference frequency: {miss}"
    if job in ("vcf37", "plink38"):
        good &= has_indel       # the insertion must be scored
    print(f"{'PASS' if good else 'FAIL'} score  {job}: hand {hand:.9f}, plink2 {pl:.9f}, PRSice-2 {pr:.9f}, "
          f"{n} variants, indel used: {has_indel}{extra}")
    ok &= good
    ok &= res["prs"].get("pgs_id") == "TOY000001" and res["run"]["prs_id"] == "TOY000001"
sys.exit(0 if ok else 1)
EOF
# A/T and C/G kept (Round 56): every PRS result has plink2 = PRSice-2, and the
# variants-only fill run uses ambiguous score variants
python3 - "$T" <<'EOF' || fail=1
import glob, json, sys
T = sys.argv[1]
ok, n = True, 0
for f in sorted(glob.glob(f"{T}/app/data/results/*/*/*/prs*/prs_result.json")):
    res = json.load(open(f)); n += 1
    if not all(res["tools_agree_on_person_raw_score"].values()):
        ok = False; print(f"FAIL agree  {f}: plink2 and PRSice-2 differ")
amb = json.load(open(f"{T}/app/data/results/vonly/TOY000001/input/prs_fill/prs_result.json"))["variants"]["selection"]["ambiguous_AT_CG_used"]
ok &= n > 0 and amb > 0
print(f"{'PASS' if ok else 'FAIL'} ambig  plink2 = PRSice-2 in all {n} PRS results; vonly fill uses {amb} A/T or C/G variants")
sys.exit(0 if ok else 1)
EOF
# PC adjustment (Round 49, names Round 74): FullAdj_Global fitted on ALL with 10 PCs,
# MidEastOnlyAdj_MiddleEast fitted on MID with 5 PCs; checked by refitting from the
# work files with plain least squares
python3 - "$T" <<'EOF' || fail=1
import json, sys
import numpy as np
T = sys.argv[1]
d = f"{T}/app/data/work/vcf37/TOY000001/input/prs"
res = json.load(open(f"{T}/app/data/results/vcf37/TOY000001/input/prs/prs_result.json"))
def table(p):
    rows = [l.split() for l in open(p) if l.strip()]
    h = [x.lstrip("#") for x in rows[0]]
    return [dict(zip(h, r)) for r in rows[1:]]
pcs = {r["IID"]: [float(r[f"PC{i}_AVG"]) for i in range(1, 11)] for r in table(f"{d}/proj_ref.sscore")}
person = table(f"{d}/proj_person.sscore")[0]
ppcs = [float(person[f"PC{i}_AVG"]) for i in range(1, 11)]
ok = True
for m, s, k in (("FullAdj_Global", "ALL", 10), ("MidEastOnlyAdj_MiddleEast", "MID", 5)):
    keep = [l.strip() for l in open(f"{d}/set_{s}.keep") if l.strip()]
    raw = {r["IID"]: float(r["SCORE1_AVG"]) for r in table(f"{d}/plink2_ref_{s}.sscore")}
    ids = [i for i in keep if i in raw and i in pcs]
    X = np.column_stack([np.ones(len(ids)), np.array([pcs[i][:k] for i in ids])])
    y = np.array([raw[i] for i in ids])
    coef = np.linalg.lstsq(X, y, rcond=None)[0]
    adj = y - X @ coef
    praw = float(table(f"{d}/plink2_person_{s}.sscore")[0]["SCORE1_AVG"])
    z = (praw - np.concatenate([[1.0], ppcs[:k]]) @ coef - adj.mean()) / adj.std(ddof=1)
    r = res["tools"]["plink2"]["methods"][m]
    good = (r["ranked_among"] == s and r["pc_regression"]["pcs"] == k and r["pc_regression"]["fitted_on"] == s
            and r["pc_regression"]["n_people"] == len(ids) and abs(r["z"] - z) < 1e-9)
    print(f"{'PASS' if good else 'FAIL'} adjust  {m}: fitted on {s} ({len(ids)} people), {k} PCs, z {r['z']:.6f} vs refit {z:.6f}")
    ok &= good
sys.exit(0 if ok else 1)
EOF
# METHODS (Round 74): our five methods in one run, the first the main one; each checked
# by recomputing it from the work files; the PCA plot table and picture
ALL5=FullAdj_MiddleEast,FullAdj_Global,Unadjusted_Global,Unadjusted_MiddleEast,MidEastOnlyAdj_MiddleEast
prs vcf37 METHODS=$ALL5 RUN_TAG=adj
python3 - "$T" <<'EOF' || fail=1
import json, sys
import numpy as np
T = sys.argv[1]
d = f"{T}/app/data/work/vcf37/TOY000001/input/prs_adj"
f = f"{T}/app/data/results/vcf37/TOY000001/input/prs_adj"
res = json.load(open(f"{f}/prs_result.json"))
base = json.load(open(f"{T}/app/data/results/vcf37/TOY000001/input/prs/prs_result.json"))
def table(p):
    rows = [l.split() for l in open(p) if l.strip()]
    h = [x.lstrip("#") for x in rows[0]]
    return [dict(zip(h, r)) for r in rows[1:]]
pcs = {r["IID"]: [float(r[f"PC{i}_AVG"]) for i in range(1, 11)] for r in table(f"{d}/proj_ref.sscore")}
ppcs = [float(table(f"{d}/proj_person.sscore")[0][f"PC{i}_AVG"]) for i in range(1, 11)]
raw = {s: {r["IID"]: float(r["SCORE1_AVG"]) for r in table(f"{d}/plink2_ref_{s}.sscore")} for s in ("ALL", "MID")}
praw = {s: float(table(f"{d}/plink2_person_{s}.sscore")[0]["SCORE1_AVG"]) for s in ("ALL", "MID")}
keep = {s: [l.strip() for l in open(f"{d}/set_{s}.keep") if l.strip()] for s in ("ALL", "MID")}
def z_of(p, ref):
    ref = np.array(ref); return (p - ref.mean()) / ref.std(ddof=1)
ok = res["methods_reported"] == ["FullAdj_MiddleEast", "FullAdj_Global", "Unadjusted_Global",
                                  "Unadjusted_MiddleEast", "MidEastOnlyAdj_MiddleEast"] and res["main_method"] == "FullAdj_MiddleEast"
ok &= sorted(res["tools"]["plink2"]["methods"]) == sorted(res["methods_reported"])
ids_all = [i for i in keep["ALL"] if i in raw["ALL"] and i in pcs]
X = lambda ids: np.column_stack([np.ones(len(ids)), np.array([pcs[i][:10] for i in ids])])
coef = np.linalg.lstsq(X(ids_all), np.array([raw["ALL"][i] for i in ids_all]), rcond=None)[0]
adj_all = lambda i: raw["ALL"][i] - np.concatenate([[1.0], pcs[i][:10]]) @ coef
p_all = praw["ALL"] - np.concatenate([[1.0], ppcs[:10]]) @ coef
M = res["tools"]["plink2"]["methods"]
for s, place in (("ALL", "Global"), ("MID", "MiddleEast")):
    ids = [i for i in keep[s] if i in raw[s] and i in pcs]
    z_all = z_of(p_all, [adj_all(i) for i in ids])
    z_none = z_of(praw[s], [raw[s][i] for i in ids])
    fa, un = M[f"FullAdj_{place}"], M[f"Unadjusted_{place}"]
    good = (abs(fa["z"] - z_all) < 1e-9 and abs(un["z"] - z_none) < 1e-9 and fa["ranked_among"] == s == un["ranked_among"]
            and fa["pc_regression"]["fitted_on"] == "ALL" and un["pc_regression"] is None)
    print(f"{'PASS' if good else 'FAIL'} method  FullAdj_{place} z {fa['z']:.4f} (recomputed {z_all:.4f}), "
          f"Unadjusted_{place} z {un['z']:.4f} ({z_none:.4f})")
    ok &= good
z_own = base["tools"]["plink2"]["methods"]["MidEastOnlyAdj_MiddleEast"]["z"]
good = abs(M["MidEastOnlyAdj_MiddleEast"]["z"] - z_own) < 1e-9 and abs(M["FullAdj_Global"]["z"] - base["tools"]["plink2"]["methods"]["FullAdj_Global"]["z"]) < 1e-9
print(f"{'PASS' if good else 'FAIL'} method  MidEastOnlyAdj_MiddleEast and FullAdj_Global = the default run's")
ok &= good
plot = table(f"{f}/pca_plot.tsv")
png = open(f"{f}/pca_plot.png", "rb").read(8)
good = (len(plot) == len(pcs) + 1 and plot[-1]["who"] == "person" and png == b"\x89PNG\r\n\x1a\n"
        and {r["population"] for r in plot if r["who"] == "reference"} - {""})
print(f"{'PASS' if good else 'FAIL'} plot    pca_plot.tsv: {len(plot) - 1} reference people + the person, populations "
      f"{sorted({r['population'] for r in plot if r['who'] == 'reference'})}; pca_plot.png written")
ok &= bool(good)
sys.exit(0 if ok else 1)
EOF
expect_stop methods_bad "METHODS: unknown method 'bogus'" env METHODS=FullAdj_Global,bogus bash $P/12_score_prs.sh vcf37 input
expect_stop methods_twice "METHODS: 'FullAdj_Global' is listed twice" env METHODS=FullAdj_Global,FullAdj_Global bash $P/12_score_prs.sh vcf37 input
expect_stop methods_empty "METHODS is empty" env METHODS=, bash $P/12_score_prs.sh vcf37 input
expect_stop methods_set "method FullAdj_MiddleEast needs the reference set MID" env METHODS=FullAdj_MiddleEast REFPOP_SETS=ALL bash $P/12_score_prs.sh vcf37 input
expect_stop method_old "METHOD and ADJUST are replaced by METHODS" env METHOD=ours bash $P/12_score_prs.sh vcf37 input
expect_stop adjust_old "METHOD and ADJUST are replaced by METHODS" env ADJUST=own bash $P/12_score_prs.sh vcf37 input
# RUN_TAG: a second result next to the first; the first is kept
prs vcf37 RUN_TAG=tagged
if [[ -s $R/vcf37/TOY000001/input/prs/prs_result.json && -s $R/vcf37/TOY000001/input/prs_tagged/prs_result.json ]]; then
  echo "PASS tag    RUN_TAG=tagged -> prs_tagged, prs kept"
else
  echo "FAIL tag    RUN_TAG: $(ls $R/vcf37/TOY000001/input)"; fail=1
fi
# PGS Catalog method (Round 54): pgsc_calc's steps with PGS Catalog's tools
# (toy files match few score variants, so no minimum overlap here)
BOTH=FullAdj_Global,MidEastOnlyAdj_MiddleEast,PGSC_EMP_NearestPop
prs vcf38 METHODS=$BOTH PGSC_MIN_OVERLAP=0 RUN_TAG=pg
prs vonly METHODS=$BOTH PGSC_MIN_OVERLAP=0 RUN_TAG=pg
# only PGSC_EMP_NearestPop: only the PGS Catalog result is redone; our earlier result is kept as it was
before=$(md5sum < $R/vcf38/TOY000001/input/prs_pg/prs_result.json)
prs vcf38 METHODS=PGSC_EMP_NearestPop PGSC_MIN_OVERLAP=0 RUN_TAG=pg
if [[ $(md5sum < $R/vcf38/TOY000001/input/prs_pg/prs_result.json) == "$before" && -s $R/vcf38/TOY000001/input/pgsc_pg/pgsc_result.json ]] \
   && ! grep -q "PRS done" "$T/prs_vcf38METHODS=PGSC_EMP_NearestPop PGSC_MIN_OVERLAP=0 RUN_TAG=pg.log" \
   && [[ $(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["method"])' $R/vcf38/TOY000001/input/pgsc_pg/pgsc_result.json) == PGSC_EMP_NearestPop ]]; then
  echo "PASS method METHODS=PGSC_EMP_NearestPop: PGS Catalog result written (named so), our methods not run, our earlier result kept"
else
  echo "FAIL method METHODS=PGSC_EMP_NearestPop"; fail=1
fi
# rows with no single other allele (other_allele blank, two inferred options), like the
# 2,351 in PGS003866: the PGS Catalog method must match them (no_oa) and give the same score
zcat $T/fx/prs_weights/TOY000001_hmPOS_GRCh38.txt.gz | awk 'BEGIN {FS = OFS = "\t"} /^#/ || /^rsID/ {print; next}
  {n++; if (n <= 60) {io = ($5 == "A" ? "C/G" : "A/T"); $5 = ""; $11 = io} print}' | gzip > $T/noOA_hmPOS_GRCh38.txt.gz
PGSC_MIN_OVERLAP=0 bash $P/pgsc_method.sh $T/pgsc_noOA $T/pgsc_noOA_final $(cdir vcf38)/genotypes.pre_imputation.vcf.gz \
  GRCh38 $T/noOA_hmPOS_GRCh38.txt.gz vcf38 PGSC_EMP_NearestPop > $T/pgsc_noOA.log 2>&1 || { echo "FAIL pgsc   no-other-allele run (log: $T/pgsc_noOA.log)"; fail=1; }
python3 - "$T" <<'EOF' || fail=1
import json, sys
T = sys.argv[1]
R = f"{T}/app/data/results"
ok = True
for job, run in (("vcf38", "pgsc_pg"), ("vonly", "pgsc_fill_pg")):
    try:
        r = json.load(open(f"{R}/{job}/TOY000001/input/{run}/pgsc_result.json"))["person"][0]
        good = r["plink2_equals_prsice2"] and r.get("Z_MostSimilarPop") not in (None, "")
        good &= abs(float(r["SUM"]) - float(r["plink2_SUM_called"])) < 1e-6   # no missing genotypes in these persons
        print(f"{'PASS' if good else 'FAIL'} pgsc   {job} {run}: SUM {r['SUM']} = PRSice-2 {r['prsice2_SUM_called']}, "
              f"Z_MostSimilarPop {float(r['Z_MostSimilarPop']):.3f}, percentile {float(r['percentile_MostSimilarPop']):.1f}")
    except Exception as e:
        print(f"FAIL pgsc   {job} {run}: {e}"); good = False
    ok &= good
try:
    a = json.load(open(f"{R}/vcf38/TOY000001/input/pgsc_pg/pgsc_result.json"))["person"][0]
    b = json.load(open(f"{T}/pgsc_noOA_final/pgsc_result.json"))["person"][0]
    same = a["SUM"] == b["SUM"] and a["Z_MostSimilarPop"] == b["Z_MostSimilarPop"]
    print(f"{'PASS' if same else 'FAIL'} pgsc   60 rows without a single other allele matched (no_oa): SUM {b['SUM']} vs {a['SUM']}")
    ok &= same
except Exception as e:
    print(f"FAIL pgsc   no-other-allele comparison: {e}"); ok = False
sys.exit(0 if ok else 1)
EOF
# Round 59: the same 60 rows in OUR method (no fill and with the 0/0 fill): the other
# allele comes from the reference panel, so the score must equal the full file's
cp $T/noOA_hmPOS_GRCh38.txt.gz $T/fx/prs_weights/NOOA000001_hmPOS_GRCh38.txt.gz
for j in "vcf38 $X/person_array_GRCh38.vcf" "vonly $X/variants_only.vcf"; do
  set -- $j
  env PRS_ID=NOOA000001 bash $P/run_pipeline.sh $1 input $2 > $T/noOA_ours_$1.log 2>&1 \
    && env PRS_ID=NOOA000001 bash $P/12_score_prs.sh $1 input >> $T/noOA_ours_$1.log 2>&1 \
    || { echo "FAIL noOA   our method on $1 (log: $T/noOA_ours_$1.log)"; fail=1; }
done
rm -f $T/fx/prs_weights/NOOA000001_hmPOS_GRCh38.txt.gz
python3 - "$T" <<'EOF' || fail=1
import json, sys
R = f"{sys.argv[1]}/app/data/results"
ok = True
for job, full, noa in (("vcf38", "prs_pg", "prs"), ("vonly", "prs_fill", "prs_fill")):
    try:
        a = json.load(open(f"{R}/{job}/TOY000001/input/{full}/prs_result.json"))
        b = json.load(open(f"{R}/{job}/NOOA000001/input/{noa}/prs_result.json"))
        sa, sb = (x["tools"]["plink2"]["methods"]["FullAdj_Global"]["person_raw_score"] for x in (a, b))
        na, nb = a["variants"]["selection"]["used"], b["variants"]["selection"]["used"]
        good = sa == sb and na == nb and all(b["tools_agree_on_person_raw_score"].values())
        print(f"{'PASS' if good else 'FAIL'} noOA   ours {job}: 60 rows without other allele: {nb} variants, score {sb} vs full file {na}, {sa}")
    except Exception as e:
        print(f"FAIL noOA   ours {job}: {e}"); good = False
    ok &= good
sys.exit(0 if ok else 1)
EOF

# the non-PGS weight file gives exactly the same result as the PGS-format file
export PRS_ID=mycustom COL_CHR=CHR COL_POS=BP COL_EFFECT=A1 COL_OTHER=A2 COL_WEIGHT=BETA
run plink38 -- $X/plink/person38.bed
prs plink38
if grep -q "already done for this file and these settings, reused" $T/plink38.log && grep -q "input type and build already worked out" $T/plink38.log; then
  echo "PASS reuse  plink38 with a second PRS: input check and cleaning reused"
else
  echo "FAIL reuse  plink38 with a second PRS: cleaning not reused (log: $T/plink38.log)"; fail=1
fi
if grep -q "PCA (no fill, this input's variants): reused" "$T/prs_plink38.log"; then
  echo "PASS reuse  plink38 with a second PRS: PCA reused"
else
  echo "FAIL reuse  plink38 with a second PRS: PCA not reused (log: $T/prs_plink38.log)"; fail=1
fi
expect_stop other_file "is already used for other input files" bash $P/run_pipeline.sh plink38 input $X/person_array_GRCh38.vcf
unset COL_CHR COL_POS COL_EFFECT COL_OTHER COL_WEIGHT; export PRS_ID=TOY000001
python3 - "$T" <<'EOF' || fail=1
import json, sys
T = sys.argv[1]
a = json.load(open(f"{T}/app/data/results/plink38/TOY000001/input/prs/prs_result.json"))
b = json.load(open(f"{T}/app/data/results/plink38/mycustom/input/prs/prs_result.json"))
same = all(abs(a["tools"][t]["methods"][m][k] - b["tools"][t]["methods"][m][k]) < 1e-9
           for t in a["tools"] for m in a["tools"][t]["methods"] for k in ("person_raw_score", "z", "percentile_rank"))
same &= a["variants"]["used"] == b["variants"]["used"]
print(f"{'PASS' if same else 'FAIL'} custom  non-PGS weight file (CHR BP A1 A2 BETA, spaces) = PGS-format file "
      f"({b['variants']['used']} variants, file {b['prs']['weight_file']})")
sys.exit(0 if same else 1)
EOF
# ---- Round 71 ----
# (1) indels whose two alleles both match the genome: a deletion (REF = the longer
# allele), unless the reference panel has the insertion. PGS Catalog's pgscatalog-match
# compares the alleles exactly, in either order (refalt / altref), with no normalising,
# and so do we since Round 72: the REF chosen here matters only for the 0/0 fill and
# the calling sites; it must still be right. The matching file is the weights as written.
D=$T/r71_indel; mkdir -p $D
python3 - $D <<'EOF'
import gzip, random, sys
d = sys.argv[1]; R = random.Random(71)
s = [R.choice("CG") for _ in range(1000)]        # no A/T, so the runs below stay as written
s[99:102] = "CAG"            # 100: deletion C(AG) -> weights give C / CAG, no panel record
s[198:201] = "GAA"           # 200: insertion A -> AA in a run of A, panel has A>AA
s[299:301] = "GT"            # 300: deletion GT -> G, panel has GT>G
s[399] = "C"                 # 400: a SNP C>G... kept away from the rest
seq = "".join(s)
open(f"{d}/g.fa", "w").write(">21\n" + "\n".join(seq[i:i + 60] for i in range(0, 1000, 60)) + "\n")
with open(f"{d}/panel.vcf", "w") as fh:
    fh.write("##fileformat=VCFv4.2\n##contig=<ID=21,length=1000>\n"
             '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP1\tP2\n"
             "21\t200\t.\tA\tAA\t.\tPASS\t.\tGT\t0|1\t0|0\n21\t300\t.\tGT\tG\t.\tPASS\t.\tGT\t0|1\t1|1\n"
             "21\t400\t.\tC\tG\t.\tPASS\t.\tGT\t0|1\t0|0\n")
head = ("###PGS CATALOG SCORING FILE - TOY\n#format_version=2.0\n#pgs_id=TOY000071\n#trait_reported=toy\n#genome_build=GRCh37\n"
        "chr_name\tchr_position\teffect_allele\tother_allele\teffect_weight{x}\n")
rows = [("21", 100, "C", "CAG", 0.1), ("21", 200, "AA", "A", 0.2), ("21", 300, "GT", "G", 0.3), ("21", 400, "G", "C", 0.4)]
for name, extra in (("w", ""), ("w_dom", "\tis_dominant")):
    with open(f"{d}/{name}.txt", "w") as fh:
        fh.write(head.format(x=extra))
        for i, r in enumerate(rows):
            fh.write("\t".join(map(str, r)) + ("\t" + ("True" if i == 3 else "False") if extra else "") + "\n")
EOF
samtools faidx $D/g.fa
plink2 --vcf $D/panel.vcf --make-pgen vzs --out $D/panel > /dev/null 2>&1
if python3 $P/prepare_score_sites.py $D/w.txt $D/g.fa GRCh37 $D/out 21 $D/panel > $D/out.log 2>&1; then
  python3 - $D/out/score_variants.GRCh37.tsv <<'EOF' || fail=1
import csv, sys
rows = {r["pos_weight_file"]: r for r in csv.DictReader(open(sys.argv[1]), delimiter="\t")}
want = {"100": ("CAG", "C", "alt", "deletion_assumed"),
        "200": ("A", "AA", "alt", "insertion_reference_panel"),   # kept as written (Round 72: no left-aligning)
        "300": ("GT", "G", "ref", "deletion_reference_panel"),
        "400": ("C", "G", "alt", "")}
ok = True
for p, w in want.items():
    r = rows.get(p, {})
    got = (r.get("ref"), r.get("alt"), r.get("effect_is"), r.get("indel_ref_from"))
    good = got == w and r.get("status") == "ok"
    ok &= good
    print(f"{'PASS' if good else 'FAIL'} indel  weight row at {p}: REF {got[0]} ALT {got[1]}, effect allele is {got[2]}"
          f"{', from ' + got[3] if got[3] else ''}" + ("" if good else f" (want {w})"))
sys.exit(0 if ok else 1)
EOF
else
  echo "FAIL indel  prepare_score_sites.py stopped (log: $D/out.log)"; fail=1
fi
# (2) rows that are not a plain additive weight: stop, or left out with NON_ADDITIVE=drop
expect_stop non_additive "not a plain additive weight" python3 $P/prepare_score_sites.py $D/w_dom.txt $D/g.fa GRCh37 $D/out_dom 21 $D/panel
if NON_ADDITIVE=drop python3 $P/prepare_score_sites.py $D/w_dom.txt $D/g.fa GRCh37 $D/out_drop 21 $D/panel > $D/drop.log 2>&1 \
   && [[ $(grep -c non_additive_not_scored $D/out_drop/score_variants.GRCh37.tsv) == 1 ]] \
   && grep -q '"non_additive_rows_left_out": 1' $D/out_drop/prs_info.json; then
  echo "PASS weights NON_ADDITIVE=drop: the dominant row is left out and counted"
else
  echo "FAIL weights NON_ADDITIVE=drop (log: $D/drop.log)"; fail=1
fi
# (3) a PRS ID that is the start of a longer one is not taken for it (TOY00000 is not TOY000001)
expect_stop prs_prefix "no weight file with 'TOY00000' in its name" env PRS_ID=TOY00000 bash $P/run_pipeline.sh prefixcase input $X/person_array_GRCh37.vcf
# (4) genotype quality: non-PASS records removed, low DP / GQ genotypes set to missing
cat > $D/gq.vcf <<'EOF'
##fileformat=VCFv4.2
##contig=<ID=21,length=1000>
##FILTER=<ID=LowQual,Description="low">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	P
21	10	.	C	G	50	PASS	.	GT:DP:GQ	0/1:30:50
21	20	.	C	G	50	LowQual	.	GT:DP:GQ	0/1:30:50
21	30	.	C	G	50	PASS	.	GT:DP:GQ	0/1:3:50
21	40	.	C	G	50	.	.	GT:DP:GQ	1/1:30:5
21	50	.	C	G	50	PASS	.	GT:DP:GQ	0/1:.:.
EOF
got=$(bash -c "source $P/lib.sh; MIN_DP=10 MIN_GQ=20 VCF_REQUIRE_PASS=yes genotype_qc $D/gq.vcf $D/gq.bcf" 2>&1)
gts=$(bcftools query -f '%POS:[%GT]\n' $D/gq.bcf 2>&1 | paste -sd ' ')
if [[ $got == "1 0 2" && $gts == "10:0/1 30:./. 40:./. 50:0/1" ]]; then
  echo "PASS gtqc  FILTER not PASS removed; DP < 10 and GQ < 20 set missing; no DP/GQ kept ($gts)"
else
  echo "FAIL gtqc  got counts '$got', genotypes '$gts'"; fail=1
fi
# (5) FASTQ: lanes are paired by name and read as one sample; files that do not pair stop
A=$D/fq; mkdir -p $A
zcat $X/person_R1.fastq.gz | awk "NR <= 16000" > $A/all_R1.fastq; zcat $X/person_R2.fastq.gz | awk "NR <= 16000" > $A/all_R2.fastq   # awk, not head: no SIGPIPE under pipefail
head -8000 $A/all_R1.fastq | gzip > $A/s_L001_R1_001.fastq.gz; tail -8000 $A/all_R1.fastq | gzip > $A/s_L002_R1_001.fastq.gz
head -8000 $A/all_R2.fastq | gzip > $A/s_L001_R2_001.fastq.gz; tail -8000 $A/all_R2.fastq | gzip > $A/s_L002_R2_001.fastq.gz
# the lanes in a mixed order: pairing goes by name
if bash $P/02_align_fastq.sh $A/lanes.bam S $FASTA_GRCh37 $A/s_L002_R2_001.fastq.gz $A/s_L001_R1_001.fastq.gz \
     $A/s_L002_R1_001.fastq.gz $A/s_L001_R2_001.fastq.gz > $A/lanes.log 2>&1 \
   && bash $P/02_align_fastq.sh $A/one.bam S $FASTA_GRCh37 $A/all_R1.fastq $A/all_R2.fastq > $A/one.log 2>&1 \
   && [[ $(samtools view -c -F 0x900 $A/lanes.bam) == 8000 ]] \
   && diff <(samtools view -F 0x900 $A/lanes.bam | cut -f1-9 | sort) <(samtools view -F 0x900 $A/one.bam | cut -f1-9 | sort) > /dev/null \
   && grep -q '"properly_paired_fraction"' $A/lanes.flagstat.json; then
  echo "PASS fastq  two lanes (R1/R2 by name, given out of order) = the same reads in one pair of files"
else
  echo "FAIL fastq  lanes (logs: $A/lanes.log $A/one.log)"; fail=1
fi
expect_stop fastq_unpaired "do not pair up" bash $P/02_align_fastq.sh $A/x.bam S $FASTA_GRCh37 $A/s_L001_R1_001.fastq.gz $A/s_L002_R1_001.fastq.gz $A/s_L001_R2_001.fastq.gz
cp $A/all_R1.fastq $A/a.fastq; cp $A/all_R2.fastq $A/b.fastq; cp $A/all_R1.fastq $A/c.fastq
expect_stop fastq_untagged "have no R1/R2" bash $P/02_align_fastq.sh $A/x.bam S $FASTA_GRCh37 $A/a.fastq $A/b.fastq $A/c.fastq
# (6) BAM files of two different samples (@RG SM) stop
B37=$(one "$W/fastq37/inputs/input/align_*/aligned.bam")
samtools view -H $B37 | sed 's/SM:[^\t]*/SM:OTHER/' > $D/h.sam
samtools reheader $D/h.sam $B37 > $D/other_sm.bam && samtools index $D/other_sm.bam
expect_stop two_samples "different samples in their read groups" bash $P/run_pipeline.sh twosm input $B37 $D/other_sm.bam
# (7) two runs on the same input at the same time: one waits for the other's lock, both
# finish, one cleaning is made and the results are the same as a run alone
cp $X/person_array_GRCh37.vcf $D/conc.vcf
for i in 1 2; do (bash $P/run_pipeline.sh conc input $D/conc.vcf > $T/conc$i.log 2>&1 && bash $P/12_score_prs.sh conc input >> $T/conc$i.log 2>&1; echo $? > $T/conc$i.rc) & done
# a third, at the same time, with another PRS on the same input file (other job folders, shared input folder)
(env PRS_ID=mycustom COL_CHR=CHR COL_POS=BP COL_EFFECT=A1 COL_OTHER=A2 COL_WEIGHT=BETA bash $P/run_pipeline.sh conc input $D/conc.vcf > $T/conc3.log 2>&1; echo $? > $T/conc3.rc) &
wait
n_clean=$(ls -d $W/conc/inputs/input/clean_*/ 2>/dev/null | wc -l)
if [[ $(cat $T/conc1.rc) == 0 && $(cat $T/conc2.rc) == 0 && $(cat $T/conc3.rc) == 0 ]] \
   && grep -q "waiting: another run" $T/conc1.log $T/conc2.log \
   && [[ $n_clean == 1 ]] \
   && cmp -s <(python3 -c "import json;r=json.load(open('$R/conc/TOY000001/input/prs/prs_result.json'));print(r['tools']['plink2']['methods']['FullAdj_Global']['person_raw_score'])") \
             <(python3 -c "import json;r=json.load(open('$R/vcf37/TOY000001/input/prs/prs_result.json'));print(r['tools']['plink2']['methods']['FullAdj_Global']['person_raw_score'])"); then
  echo "PASS conc   3 runs at once on one input: all finished, one waited for the lock, one cleaning shared by both PRS, score = the run alone"
else
  echo "FAIL conc   concurrent runs (logs: $T/conc1.log $T/conc2.log $T/conc3.log; cleanings: $n_clean)"; fail=1
fi
# (8) sample QC: qc.json in the results; a flag shows in prs_result.json; QC_ACTION=stop stops
if python3 - "$R" <<'EOF'
import json, sys
R = sys.argv[1]
for job in ("vcf37", "bam37", "gvcf37"):
    q = json.load(open(f"{R}/{job}/TOY000001/input/qc.json"))
    assert "flags" in q and q["samples"][0]["call_rate"] > 0.5, job
q = json.load(open(f"{R}/bam37/TOY000001/input/qc.json"))
assert q["reads"]["mapped_fraction"] > 0.9 and "site_depth" in q and "het_allele_balance" in q, q.keys()
EOF
then echo "PASS qc     qc.json written (genotypes; reads: mapped fraction, depth, allele balance)"
else echo "FAIL qc     qc.json"; fail=1; fi
cp $X/missing_one.vcf $D/qcflag.vcf
run qcflag QC_MAX_MISSING=0 -- $D/qcflag.vcf
prs qcflag
if grep -q "Sample QC flag: missing genotypes" $R/qcflag/TOY000001/input/prs/prs_result.json; then
  echo "PASS qc     a sample QC flag is shown in prs_result.json"
else
  echo "FAIL qc     the sample QC flag is not in prs_result.json"; fail=1
fi
expect_stop qc_stop "sample QC flags (QC_ACTION=stop)" env QC_MAX_MISSING=0 QC_ACTION=stop bash $P/run_pipeline.sh qcflag input $D/qcflag.vcf

# ---- Round 73: coverage weight W (share of the score's weight measured) ----
# three people with the same genotypes: all of the array file, 90% of its records, and
# chromosome 21 only. W must fall with the measured weight; weighted z = W x z; the
# weighted rank percentile is the share of reference people whose z is below W x z.
awk '/^#/ || (++n % 10)' $X/person_array_GRCh37.vcf > $D/w90.vcf
awk '/^#/ || /^chr21\t/' $X/person_array_GRCh37.vcf > $D/w21.vcf
run w90 -- $D/w90.vcf
prs w90 METHODS=FullAdj_Global,MidEastOnlyAdj_MiddleEast,PGSC_EMP_NearestPop PGSC_MIN_OVERLAP=0
run w21 -- $D/w21.vcf
prs w21
python3 - "$R" "$W" <<'EOF' || fail=1
import csv, json, sys
R, W = sys.argv[1:]
ok, ws = True, {}
for job in ("vcf37", "w90", "w21"):
    res = json.load(open(f"{R}/{job}/TOY000001/input/prs/prs_result.json"))
    wd = f"{W}/{job}/TOY000001/input/prs"
    # hand W: |BETA| of the score-file variants with a called genotype / |weight| of every weight-file row
    called = {l.strip() for l in open(f"{wd}/person_called.snplist")}
    meas = sum(abs(float(r["BETA"])) for r in csv.DictReader(open(f"{wd}/score_file.tsv"), delimiter="\t") if r["SNP"] in called)
    tot = sum(abs(float(r["effect_weight"])) for r in csv.DictReader(open(f"{wd}/../score_variants.GRCh37.tsv"), delimiter="\t"))
    w = res["coverage_weight"]["W"]; ws[job] = w
    good = abs(w - meas / tot) < 1e-9
    ref = {}
    for r in csv.DictReader(open(f"{R}/{job}/TOY000001/input/prs/reference_scores_by_method.tsv"), delimiter="\t"):
        ref.setdefault((r["tool"], r["method"]), []).append(float(r["adjusted_score"]))
    for tool, t in res["tools"].items():
        for m, a in t["methods"].items():
            cw = a["coverage_weighted"]
            zs = [(x - a["reference_adjusted_mean"]) / a["reference_adjusted_sd"] for x in ref[(tool, m)]]
            rank = 100 * sum(z < cw["z"] for z in zs) / len(zs)
            good &= abs(cw["z"] - w * a["z"]) < 1e-12 and abs(cw["percentile_rank"] - rank) < 1e-9 and cw["W"] == w
    ok &= good
    print(f"{'PASS' if good else 'FAIL'} weight {job}: W {w:.4f} (hand {meas / tot:.4f}); weighted z = W x z and "
          f"weighted percentile from the reference z-scores, every tool and method")
good = ws["vcf37"] > ws["w90"] > ws["w21"] > 0
print(f"{'PASS' if good else 'FAIL'} weight W falls with the weight measured: all {ws['vcf37']:.3f} > 90% {ws['w90']:.3f} > chr21 only {ws['w21']:.3f}")
ok &= good
p = json.load(open(f"{R}/w90/TOY000001/input/pgsc/pgsc_result.json"))
cw, z = p["person"][0]["coverage_weighted"], float(p["person"][0]["Z_MostSimilarPop"])
good = 0 < cw["W"] < 1 and abs(cw["z"] - cw["W"] * z) < 1e-12 and p["coverage_weight"]["W"] == cw["W"]
print(f"{'PASS' if good else 'FAIL'} weight PGS Catalog method w90: W {cw['W']:.4f}, weighted z = W x Z_MostSimilarPop")
sys.exit(0 if ok and good else 1)
EOF
echo; [[ $fail == 0 ]] && echo "ALL CODE TESTS PASSED" || { echo "SOME CODE TESTS FAILED"; exit 1; }
