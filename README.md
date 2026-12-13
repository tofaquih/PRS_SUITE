# prs_estimate

Polygenic risk score pipeline. Takes raw genetic data from one person (GRCh37 or GRCh38), cleans it, scores it with a PGS Catalog score (currently the CAD score PGS003866 from the Arab cardiometabolic paper), places the person in a reference population and reports a risk band. Runs in Docker; a web page that reads the results comes later.

Last updated: 2026-12-04 (Round 69). History of every decision: `LOG.md`. Rules for working on this project: `CLAUDE.md`. Script audit: `AUDIT_2026-11-27.md`.

## Status

| Part | Status |
|---|---|
| Container (conda tools, PRSice-2, Beagle 5.5, bref3) | Built and checked by user |
| Reference data (both builds) + high-LD region files | Complete (high-LD files: `reference/pca/`, from pgsc_calc commit 72ee54f) |
| Genetic file handling (`run_pipeline.sh`) | Written, code-tested. Real test: case001 (.bed, .vcf, WGS variants-only) ran. CRAM supported and code-tested (Rounds 53, 64: index found under other names), real CRAM (case002) ran (Round 65 code). Round 66: BAM/CRAM/FASTQ → whole-genome gVCF once, reused by every PRS; gVCF accepted as input. Code-tested (107 pass); not yet run on real data |
| PRS step (`12_score_prs.sh`): PRSice-2 + plink2, PC adjustment, percentiles, bands | Written, code-tested (Round 42). Real run on case001 pending the Round 42 files |
| PRS coverage weight (z_adjusted = weight × z) | Decided (Round 52). In the simulation; not yet in the pipeline (needs the current pipeline scripts) |
| A3: weight-file variants with no single other allele (2,351 of 10,440) | Rebuilt (Round 60): the variant is the reference panel's record with the effect allele; matched by pgscatalog-match; reference scored on the person's own variants. Code-tested (same score as the full toy file, with and without fill) |
| A/T and C/G score variants kept in both methods (Round 56) and in cleaning (Round 57) | Built, code-tested (85 pass) |
| Audit replacements (Round 55): pgscatalog-format/-match (weights), plink2 --keep-if (sets), pgscatalog-intersect (PCA variants), bcftools +fixref (build check), plink2 (sample QC) | Built, code-tested (83 pass). Needs the pgscatalog env (Dockerfile line, Round 54) for every method |
| Comparison script (`compare_results.py`), web page (`backend/web/`) | Written, checked on toy results (Round 44) |
| Health score: truth simulation (`sim/cad_prs_simulation.R`) | Rebuilt on published values (Round 51), coverage section added (Round 52), run |
| Health score model, API | Not started |

## Source of the weights

- Paper: Shim I, et al. *Clinical utility of polygenic scores for cardiometabolic disease in Arabs*. Nat Commun 14:6535 (2023). doi:10.1038/s41467-023-41985-1
- Score: PGS Catalog publication PGP000501, CAD score PGS003866 (lassosum2, 10,440 variants). Files: `PGS003866_hmPOS_GRCh37.txt.gz`, `PGS003866_hmPOS_GRCh38.txt.gz` (md5 checked). Contains indels (longest allele 72 letters).

## Run jobs from a list (run_case_v2.sh)

`jobs.txt`, one job per line: `CASE PRS_ID FILE [LABEL] [METHODS] [THREADS]` (FILE in data/uploads/CASE/; LABEL, default the file type, names the input when a case has two files of one type; METHODS, the methods for that job only, comma-separated, otherwise `--methods` or the default; THREADS, CPU threads for that job only, 1–256, otherwise `-e THREADS=N` or 2. The optional columns go in any order: METHODS by its names, THREADS by being a number, the rest is the LABEL, which therefore cannot be only digits):
```
case001 PGS003866 <the bed file name>
case001 PGS003866 <the VCF file name>
case001 PGS003867 <the bed file name>
case001 PGS003867 <the VCF file name>
case001 PGS003866 <the CRAM file name>  cram  FullAdj_Global,PGSC_EMP_NearestPop  8
```
```
bash run_case_v2.sh --fill jobs.txt        # --fill = always fill 0/0 (WGS variant files); --nofill; default auto; --redo
bash run_case_v2.sh --fill -e RUN_TAG=mid5 jobs.txt   # results to prs_fill_mid5/, earlier prs_fill/ kept
bash run_case_v2.sh --fill --methods FullAdj_Global,Unadjusted_Global jobs.txt   # methods to run and report (below), first = main
bash run_case_v2.sh --as-me --fill jobs.txt   # containers run as you: files in data/ are yours, not root's
```
Methods (`--methods` / `METHODS`, Round 74; comma list, no spaces; default `FullAdj_Global,FullAdj_MiddleEast,PGSC_EMP_NearestPop`):

| Method | Ancestry (PC) adjustment | Ranked among |
|---|---|---|
| `FullAdj_Global` | fitted on all reference people (PC1–10) | all reference people (ALL) |
| `FullAdj_MiddleEast` | fitted on all reference people (PC1–10) | the Middle East people (MID) |
| `Unadjusted_Global` | none | ALL |
| `Unadjusted_MiddleEast` | none | MID |
| `MidEastOnlyAdj_MiddleEast` | fitted on MID only (PC1–5); testing only | MID |
| `PGSC_EMP_NearestPop` | PGS Catalog method (pgsc_calc steps, no Nextflow; results in pgsc_fill/ etc.), empirical, no PC adjustment | the person's nearest population |

Several run_case_v2.sh (or run_pipeline.sh / 12_score_prs.sh) can run at the same time, on the same input too (Round 71): every shared folder is built under a lock, a second run waits for it and reuses it. CASE, PRS_ID and LABEL: letters, digits, `.`, `_`, `-`.
After a successful PRS step, its intermediate files (`data/work/CASE/PRS_ID/TYPE/prs*`) are deleted; results stay in `data/results/`.
Made once and reused by every PRS (Round 48): the input check and cleaning (`data/work/CASE/inputs/LABEL/`: `info_KEY`, `align_KEY`, `gvcf_KEY`, `clean_KEY`, each named by a key over the input files and settings, Round 71), the person's genotypes as a plink2 file set, the PCA without fill (per input), the PCA reference part with fill (per build, `reference/pca/cache/`).

## case001 test run (fixed commands: use exactly these)

```
cd ~/prs_estimate
docker build -f backend/Dockerfile -t prs_estimate .
bash run_case_v2.sh --fill jobs.txt
docker run --rm -v $HOME/prs_estimate/data:/app/data prs_estimate python3 /app/pipeline/compare_results.py case001
```
To redo from scratch: `bash run_case_v2.sh --fill --redo jobs.txt`.
Never put environment.yml or the Dockerfile in a delivery.

## Image (Round 67)

- Base image pinned by digest: `condaforge/miniforge3@sha256:006e761a6dcdb6e19e885c54616cad054c960a1191ce92fdf6fbbb9b34e9a279`.
- The `pgscatalog` and `fraposa` envs are made first, with the image's own conda (libmamba solver: about 1 minute), then `environment.yml` updates the base env. Editing `environment.yml` no longer rebuilds those two envs.
- `environment.yml` pins the tools and python libraries the code tests passed with: python 3.13, bcftools/htslib/samtools 1.25, plink2 2.0.0b1.post4, plink 1.90, bwa 0.7.19, crossmap 0.7.4, pandas 3.1.2, numpy 2.4.6, scipy 1.17.1, matplotlib-base 3.11.2, openjdk 27.0.1.1 (Round 71: fastapi 0.165.0, uvicorn 0.55.0, python-multipart 0.0.34, curl 8.23.0). Unpinned, the base env had gone to python 3.12 and conda 23.9.0, whose old solver took 58 minutes for the two envs.
- Round 71: the vendor files are checked by SHA-256 at build. PRSice_linux (2.3.5): `81f7b40c5e096ef2ed60e872ea40d808990c0c474b1a6a0d19000609339fd8a1`. Beagle: put the sum of your jar (`sha256sum vendor/beagle.27Feb25.75f.jar`) in `ARG BEAGLE_SHA256=` in the Dockerfile once; the build stops while it is empty. `HOME` and `MPLCONFIGDIR` are /tmp, so the image runs as any user.
- Round 68: pgscatalog and fraposa in two separate RUN steps (changing one does not rebuild the other); conda's download folder (/opt/conda/pkgs) is a BuildKit cache mount, kept between builds and not in the image (replaces `conda clean -afy`).

## How to run (one person, step by step)

```
cd ~/prs_estimate
docker build -f backend/Dockerfile -t prs_estimate .
docker run --rm prs_estimate bash /app/tests/run_code_tests.sh       # must end: ALL CODE TESTS PASSED

M="-v $HOME/prs_estimate/reference:/app/reference -v $HOME/prs_estimate/data:/app/data -v $HOME/prs_estimate/logs:/app/logs"

# step 1: clean the file           (CASE = the person, LABEL = a short name for this input)
docker run --name case001_bed -e PRS_ID=PGS003866 $M prs_estimate \
  bash /app/pipeline/run_pipeline.sh case001 bed /app/data/uploads/case001/<the bed file name>
# step 2: PRS (variants-only files get the 0/0 fill)
docker run --name case001_bed_prs -e PRS_ID=PGS003866 $M prs_estimate \
  bash /app/pipeline/12_score_prs.sh case001 bed
# step 2b (variants-only files only): PRS without the fill
docker run --name case001_bed_prs_nofill -e PRS_ID=PGS003866 -e FILL_HOM_REF=no $M prs_estimate \
  bash /app/pipeline/12_score_prs.sh case001 bed
```

- `PRS_ID` is required on every run (Round 43). The weight files are the files in `reference/prs_weights/` whose **name contains** `PRS_ID`; each file's build is read from its name (`GRCh37` / `GRCh38` in it). If the person's build has no file, the other build's file is lifted. The run stops if nothing matches, if a matching name has no build in it, or if one build has two files.
- Any weight file works (PGS Catalog or not): tab- or space-separated, with a header line. Columns default to the PGS Catalog names; name others with `-e COL_CHR=CHR -e COL_POS=BP -e COL_EFFECT=A1 -e COL_OTHER=A2 -e COL_WEIGHT=BETA`. A missing column stops the run and lists the file's columns. Effect sizes must be on the additive (beta / log-odds) scale.
- Other settings, all with `-e NAME=value`: `INPUT_BUILD` (GRCh37/GRCh38, when detection fails), `FASTQ_ALIGN_BUILD` (required for FASTQ), `IMPUTE` (default `no`), `FILL_HOM_REF` (default `auto`), `DROP_AMBIGUOUS` (default `no` since Round 57: A/T and C/G kept, assumed on the forward strand), `CAPTURE_BED` (exome capture regions for the fill), `SEQTYPE_WGS_MIN_VARIANTS` / `SEQTYPE_EXOME_MAX_VARIANTS` (default 1,000,000 / 300,000), `PCS_PER_SET` (default `ALL=10 MID=5`).
- Container names must be new each time: `docker rm <name>` first to reuse one.

### Run a whole case in one go

`run_case.sh` (in `~/prs_estimate/`) deletes the case's results and work files, then cleans and scores every input; variants-only inputs are scored with and without the fill:
```
bash run_case.sh case001 PGS003866 bed=<bed file name> vcf=<vcf file name>
```

### Look at the results

Web page (reads `data/results/`, read-only), then open http://localhost:8000:
```
docker run -d --name prs_web -p 127.0.0.1:8000:8000 \
  -v $HOME/prs_estimate/data:/app/data -v $HOME/prs_estimate/backend/web:/app/web \
  prs_estimate uvicorn app:app --host 0.0.0.0 --port 8000 --app-dir /app/web
```
Pick the case and the **method** (buttons; only methods that were run are shown): ALL · all (default), PGS Catalog (empirical, closest population), MID · all, then ALL/MID · own and · none. Rows: one per scored input and run, with the variants used / usable and the 0/0 fill count for that method, z, percentile, band, plink2 = PRSice-2. Click a row for its tile: the method's reference distribution with the person's z (rank percentile on the "rank" button), every method's result for that input (click one to switch), and the variants table (ours and the PGS Catalog method side by side: used, A/T–C/G used, scored from frequency, not in the file, not in the reference panel, A/T–C/G left out, multiallelic/duplicate, filled 0/0). Sample QC flags show above the plot, the QC numbers and inferred sex under Details. The page has no login: the port is opened on this computer only (127.0.0.1). The page needs no image rebuild (backend/web is mounted). Stop it with `docker rm -f prs_web`.

Share the page as a single HTML file (Round 81): it opens in any browser without the app or the network and stays interactive (case list, rows, methods, figures). It holds the people's genetic results: send it only to people who may see them.
```
docker run --rm -v $HOME/prs_estimate/data:/app/data -v $HOME/prs_estimate/backend/web:/app/web prs_estimate python3 /app/web/export_case_html.py
```
Every case → `data/exports/all_cases.html`. Only some cases: add their names (`... export_case_html.py case001 case004` → `data/exports/case001_case004.html`).

Terminal version:
```
docker run --rm -v $HOME/prs_estimate/data:/app/data prs_estimate python3 /app/pipeline/compare_results.py case001
```

## Results

```
data/results/CASE/PRS_ID/LABEL/          only what you read
  input_info.json        file type, genome build, how it was decided
  prs_info.json          the weight file's header lines, file name, columns used
  qc.json                call rate, heterozygosity (meaningless for variants-only files)
  coverage_report.json   score variants found at each stage
  covered_regions.bed.gz FASTQ/BAM/CRAM only (Round 76): regions the reads cover with depth >= MIN_DP (10), the
                         whole-genome gVCF's records with FORMAT/DP >= 10 written by bcftools query; usable as
                         CAPTURE_BED for an exome VCF of the same person (same build)
  prs/ or prs_fill/ or prs_nofill/
    prs_result.json      everything about the score (below)
    score_file.tsv       the variants actually used, with effect allele and weight
    reference_scores_by_method.tsv  every reference person's raw and adjusted score for each method (for plots)
    pca_plot.tsv / pca_plot.png         reference people (by population) and the person on PC1/PC2, PC3/PC4
data/work/CASE/inputs/LABEL/             the input check and cleaning, kept for every PRS:
  input_info.json, clean/ (clean_PRS_ID/ for BAM/FASTQ/gVCF): input.vcf.gz (before cleaning),
  gvcf/person.g.vcf.gz (BAM/CRAM/FASTQ: the whole-genome gVCF made once; gVCF input: the uploaded gVCF joined),
  genotypes.pre_imputation.vcf.gz (cleaned), qc.json, person_all.* (plink2), PCA caches
data/work/CASE/PRS_ID/LABEL/             PRS-specific files (weights; prs*/ deleted by run_case_v2.sh)
reference/pca/cache/                     PCA reference part for the 0/0 fill, once per build
logs/CASE.PRS_ID.LABEL.log
```

**Coverage-weighted result** (Round 73): W = Σ|weight| of the score variants measured in the individual (matched, in the reference panel, genotype called) ÷ Σ|weight| of every row of the weight file; 1 = every variant measured. A variant not in the file, not in the reference panel, or with a missing genotype (`./.`) counts as not measured. Weighted z-score = W × z-score; the weighted percentile is the share of the reference people whose z-score is lower than it (and from the normal curve), with its risk group. Reported for every method (`coverage_weighted` in `prs_result.json`, `coverage_weight` for W and its sums) and for the PGS Catalog method (W × Z_MostSimilarPop, `pgsc_result.json`), and on the web page next to the unweighted result.

`prs_result.json` holds: the run (case, PGS ID, label, build, fill), the PGS header, `methods_reported` and `main_method`, per tool (plink2, PRSice-2) and per method (`tools.TOOL.methods.METHOD`): the set ranked among, raw score, PC-adjusted score, z, percentile by z (normal curve), percentile by rank, the band for each, a flag when the two bands disagree; the PC regression; variant counts at each selection step; 0/0 fill counts; the band definitions; notes.

## What the PRS step does (decisions in LOG Rounds 40–42)

1. Score = weights as published, average over the variants used (default of both tools).
2. Variants used = usable weight-file variants the person's file has, that are also in the reference population (a missing genotype is scored with the reference set's allele frequency, as pgsc_calc does; Round 61), matched by PGS Catalog's `pgscatalog-match` (Round 55; its defaults: multiallelic removed, strand flips checked, rows without other allele matched by the effect allele; A/T and C/G KEPT with `--keep_ambiguous` and PRSice-2 `--keep-ambig`, Round 56, in both methods. Array input keeps them too since Round 57, `DROP_AMBIGUOUS=no`). Weight file read by `pgscatalog-format`. Results include `match_summary.csv`.
2a. Match rate (Round 78; Round 80: genotypes only) = variants used with a called genotype / every variant of the weight file (a `./.` scored from the allele frequency does not count; PGS Catalog's 75% minimum counts presence in the file instead). Below `MATCH_WARN` (0.75): a warning in the log, in `prs_result.json` notes and on the page. Below `MATCH_STOP` (0.5): the run stops with one line, `match rate X% (N of M score variants with a genotype) is below MATCH_STOP (0.5): run stopped`. Both are settings (`-e MATCH_STOP=0` turns the stop off).
3. Reference population: PGS Catalog HGDP+1kGP set of the same build. Two sets, always both: **ALL** (3,942) and **MID** (158, SuperPop = MID). Relatives kept.
4. Reference genotypes are normalised like the person's (multiallelic split, indels left-aligned, REF checked against the genome).
5. Missing genotypes of reference people: filled from each set's own allele frequencies (plink2; PRSice-2 does the same within the set).
6. PCA: unrelated reference people, pgsc_calc settings (PCA variants chosen by `pgscatalog-intersect` PCA_ELIGIBLE, Round 55: non-ambiguous bi-allelic SNPs, missing < 10%, people missing < 10%, MAF > 5%, HWE p > 1e-4, autosomes, duplicates removed, LD prune 1000 50 0.05, high-LD regions excluded), 10 PCs, limited to the person's variants (variants-only files with fill: all reference PCA variants). Person and reference placed on the PCs by plink2 projection.
7. Adjustment and ranking set, chosen by the method (`--methods` / `METHODS`, Round 74, table above; before: `--method`/`--adjust`, which now stop with the new name). A fit extrapolates when the person is outside the people it was fitted on, on the PCs (case001: MID, PC3/PC4, for `MidEastOnlyAdj_MiddleEast`); prs_result.json says so in `pca.person_position_per_set` and the notes.
8. Percentile by z (normal curve) and by rank; band for each: very low ≤ 10, low > 10–20, normal > 20 to < 80, high 80 to < 90, very high ≥ 90 (exactly on a cutoff → the more extreme band).
9. To build (Round 52, decided): coverage weight = √(Σ w² over variants used / Σ w² over all variants in the weight file); z_adjusted = weight × z, written to `prs_result.json` with the weight, the variant counts, and how many weight-file variants the reference panel lacks. Weights only, no allele frequency.

### Variants-only files (WGS/exome VCF or PLINK with no 0/0 at all)

Detected automatically. Score and PCA sites missing from the file are filled as 0/0, **only where the original input has no record at that position** (a position the original has but cleaning removed stays missing). `FILL_HOM_REF=no` scores the file as it is (the result then carries a note: the PCs are biased).

**Before any fill (auto or forced): WGS or exome** (Round 50). From the number of variant records and the input's header lines:
- ≥ 1,000,000 records → WGS; ≤ 300,000 → exome; in between → unclear.
- Header words: exome / WES / capture / bait / target / .bed → exome; wgs / whole genome → WGS. A header that contradicts the count → unclear.
- WGS → fill everywhere. Exome or unclear → the run stops unless `-e CAPTURE_BED=/app/data/uploads/CASE/<file>.bed` is given; then the fill is made only inside the capture regions. The result's notes say which.

## Cleaning (`run_pipeline.sh`)

| Input | Steps |
|---|---|
| VCF (one or several files of one person) | 01 → 05 → 07 → 08 → 11 (09/10 if IMPUTE=yes) |
| PLINK | 01 → 04 → 05 → 07 → 08 → 11 (09/10 if IMPUTE=yes) |
| BAM/CRAM | 01 → 03 → 07 → 08 → 11 (03, Round 66: a whole-genome gVCF, made once per input and reused by every PRS: chromosomes 1–22 in pieces of `GVCF_PIECE_MB` (10 Mb, Round 75), `THREADS` pieces at a time, so every thread stays busy (set THREADS to your number of cores for speed), `samtools view` → `bcftools mpileup --gvcf 0` → `bcftools call -m --gvcf 0`, one sample named "person"; then the score + PCA sites taken from it. A CRAM made with another FASTA is read with its own reference fetched by checksum from EBI, cached in `reference/cram_ref_cache/`; sites where the two FASTAs differ are left out and listed) |
| FASTQ | 01 → 02 → 03 → 07 → 08 → 11 (a new alignment deletes the old gVCF) |
| gVCF (bcftools, GATK, DRAGEN; one or several files) | 01 → 05 (once per input) → score + PCA sites from the gVCF → 07 → 08 → 11. Detected automatically (0/0 blocks with `END`); a gVCF and a plain VCF together → stop |

**Sites from a gVCF** (`gvcf_at_sites`, lib.sh, Round 66): `bcftools merge --gvcf` of the gVCF with the sites written as a VCF. A site inside a 0/0 block → 0/0 with the site's REF and ALT; a site with a variant record → that record; a site with no record (no reads) → missing. Only the records overlapping the sites are read; chromosome names are matched to the FASTA (1 ↔ chr1); `<*>`, `<NON_REF>`, `*` are dropped after splitting. No 0/0 fill is needed (the file has real 0/0s). Since Round 66 the genotypes from reads are no longer called at the score's own alleles (`call -C alleles`): a site with only the reference base is 0/0, a variant is reported with the alleles seen in the reads.

Cleaning (`07`) keeps chromosomes 1–22, splits multiallelic sites, fixes REF/ALT and strand of SNPs (array mode), keeps A/T and C/G SNPs on the strand they are written on, swapping REF/ALT and genotypes where the ALT is the genome base (`+fixref -m flip-all`, `DROP_AMBIGUOUS=no`, default since Round 57; `yes` removes them), keeps indels whose REF matches the genome (Round 42 fix: all indels were being removed), keeps indels where they are written (Round 72: not left-aligned, as PGS Catalog matches them), and writes `*.harmonize_counts.tsv` (variants removed at each step). The input must contain exactly one person (Round 42).

**Genotype quality** (Round 71, settings in config.sh): records whose FILTER is not PASS or `.` are removed (`VCF_REQUIRE_PASS=yes`); genotypes with `FORMAT/DP < MIN_DP` (10) or `GQ < MIN_GQ` (20) are set to missing, where the file has those fields. Calling from reads: mapping quality ≥ `CALL_MIN_MAPQ` (20), base quality ≥ `CALL_MIN_BASEQ` (20); gVCF blocks are split at `MIN_DP`.

**Sample QC** (`08`, `qc.json`; flags only, nothing removed): call rate, heterozygosity, allele balance of heterozygous SNVs, median depth at the sites, reads (mapped, duplicates, depth, base quality, error rate), inferred sex. Flags: missing > `QC_MAX_MISSING` (0.05), allele balance outside 0.25–0.75 for > `QC_MAX_HET_AB_OUTSIDE` (0.2) of hets, mapped < `QC_MIN_MAPPED` (0.9), duplicates > `QC_MAX_DUPLICATES` (0.3), median depth < `QC_MIN_SITE_DEPTH`, sex ≠ `EXPECTED_SEX` (if set). `QC_ACTION=warn` shows them with the result; `stop` stops the run.

**FASTQ lanes**: give every R1 and R2 file; they are paired by name (`R1`/`R2` or `_1`/`_2`). **BAM/CRAM**: several files must name one sample (`@RG SM`).

## Scripts (`backend/pipeline/`)

| Script | What it does |
|---|---|
| `config.sh` | Every path and setting. |
| `lib.sh` | Shared helpers. |
| `run_pipeline.sh` | Step 1: cleaning and coverage for one input. |
| `12_score_prs.sh` | Step 2: the PRS. Helpers: `prs_helpers.py`, `fill_hom_ref.py`, `score_percentiles.py`. |
| `find_weight_files.py` | Finds the PRS's weight files by name (`PRS_ID`) and reads each one's build from its name. |
| `prepare_score_sites.py` | (Round 72: indels are matched as PGS Catalog does: alleles as written, either order, no left-aligning of the weights, the person or the reference. Round 71: deletions written with both alleles on the genome get REF = the longer allele unless the reference panel has the insertion, column `indel_ref_from`, used for the 0/0 fill and calling sites; non-additive rows stop the run, or are left out with `NON_ADDITIVE=drop`.) Reads the weight file with `pgscatalog-format` (custom `COL_*` files first copied into PGS Catalog column names): genome positions for calling/fill/coverage (REF from the genome, indels left-aligned; rows without an other allele: the reference panel's variant with the effect allele, column `other_allele_from`), statuses, the file for `pgscatalog-match`, `prs_info.json`. |
| `lift_weight_positions.py` | Only if a build's weight file is missing: lifts the other build's positions. |
| `01`–`11` | Identify input (build check: `bcftools +fixref`), align FASTQ, call BAM, PLINK→VCF, merge, (06 unused, kept), clean, QC (`plink2 --missing --sample-counts`), impute, DR2 filter, coverage report. |

## Code tests (`tests/`)

Toy genome, panels, reference population, weights (with one insertion) and one toy person. Checks: every input type on both builds against the true genotypes (indel included), required-setting stops (FASTQ build, PRS_ID, two weight files for one build, missing columns, two people), a non-PGS weight file giving the same score as the PGS-format file, the PRS step (plink2 = PRSice-2 = hand calculation from the true genotypes, indel scored, missing genotype scored with the reference frequency), rows without an other allele (same score as the full file, with and without fill), variants-only fill and no-fill (a site removed by cleaning is not filled; removed 0/0 sites come back as 0/0). Round 71: deletion/insertion REF, NON_ADDITIVE, PRS_ID prefix, FILTER/DP/GQ, FASTQ lanes, two samples in BAMs, three runs at once on one input, sample QC flags. They prove the code works; they say nothing about real data.

## Health score truth simulation (`sim/cad_prs_simulation.R`, Rounds 51–52)

Base R only: `Rscript cad_prs_simulation.R` (about 45 s), writes `simulation_summary.csv` and `coverage_summary.csv`. The true logistic model for CAD uses age group, sex, BMI (continuous), current smoking, hypertension and PRS z. The script compares a clinical model (age group, sex, WHO BMI category, smoking, hypertension) with + PRS z, + PRS category −2..+2 (one number) and + PRS category (factor) on a test half: AUC, Nagelkerke R², sensitivity, specificity, false negatives and false positives (high risk = predicted risk ≥ population prevalence), the clinical model's errors fixed and new errors made, and continuous NRI. It prints a population check against the sources, the top vs bottom PRS decile OR (check against the paper's 3.94), a coverage section (raw z vs weight × z for people with coverage weight 1 / 0.8 / 0.6 / 0.4; scenario values), and a true-risk table at age 50–59.

Every value is cited in the script:
| Input | Value | Source |
|---|---|---|
| Age groups 30–39/40–49/50–59/60–70 | sizes 5877/4858/3479/2918; CAD 3.9/4.6/6.3/9.3% | CADISS, Al-Nozha 2004, Saudi Med J 25:1165 |
| CAD prevalence | 5.5% | CADISS |
| Men | 47.5% | CADISS Table 4 counts |
| Female OR | 0.77 (β −0.262) | CADISS final model (coding not stated; crude 6.6% men vs 4.4% women) |
| BMI | men 27.49 ± 5.01, women 29.64 ± 6.23; OR 1.015 per kg/m² | Al-Nozha 2005, Saudi Med J 26:824; CADISS |
| Current smoking | 12.8%; OR 3.63 | CADISS; INTERHEART Middle East (Gehani 2014) |
| Hypertension | 26%; OR 2.48 | CADISS; INTERHEART (Yusuf 2004), adjusted for age, sex, smoking |
| PRS | OR/SD 1.51 (1.42–1.61); categories at the 10/20/80/90th percentiles | Shim 2023; project bands |

The paper's OR 1.51 = liability R² about 0.04 (LOG Round 50). Simulation settings only (not facts): seed, N 20,000, 50 replicates, coverage scenario weights.

## Choices I made (veto any of them; see the audit, section B)

`THREADS = nproc`; Beagle-dropped score variants added back; plink2 projection with `no-mean-imputation variance-standardize`; band cutoff ties → more extreme band; rank = % strictly lower, SD with n−1; fill skips positions with other alleles; FASTQ read group / sample name "person" (Round 63; was the file name), duplicates marked; BAM calls need no minimum depth; lift does not complement `hm_inferOtherAllele`; reference records searched ±250 bp around each indel score variant (SNPs: exact position) before normalising.

## Tool: covered regions from FASTQ (`tools/fastq_coverage_bed.sh`, separate, no PRS)

Not part of the PRS. `fastq_coverage_bed.sh NAME BUILD R1 [R2]` (threads: `-e THREADS=N`, default 4): one FASTQ (single-end) or R1 and R2 (paired) of one person → `data/exomebeds/NAME.bed.gz` (regions with depth ≥ 10; work files in `data/exomebeds/work/NAME/`), with bwa mem, samtools fixmate/sort/markdup, bcftools mpileup/call --gvcf per chromosome 1–22 and bcftools query `FMT/DP>=10`. The same BED the pipeline writes for reads input, without running the PRS. Usage in the script's header.

## Future: GPU calling with NVIDIA Parabricks

The whole-genome gVCF from BAM/CRAM/FASTQ is the slowest step, and samtools/bcftools run on the CPU only. NVIDIA Parabricks (free) runs GATK HaplotypeCaller or DeepVariant on the GPU, with gVCF output, many times faster. Needs: an NVIDIA GPU with at least 16 GB memory, the NVIDIA container toolkit in WSL2/Docker, and its image (~10 GB). It is a different caller (HaplotypeCaller re-assembles each region's haplotypes; DeepVariant uses a neural network), so genotypes differ at low depth, indels and repeats: before switching, call one person both ways and compare the genotypes at the score sites and the PRS results.

## Open decisions

1. A3: built in Round 55 (pgscatalog-match); to check on the real weight file (2,351 rows).
2. A9: imputation of a variants-only file. You chose "fill 0/0 first, then impute"; my concern (Round 42): filling every panel site leaves nothing to impute, so the result equals the fill result, at a large cost. Awaiting your answer.
3. DR2 for a single person (Round 23 finding).
4. FASTQ alignment build (`FASTQ_ALIGN_BUILD`).
5. LD proxy substitution: minimum r² and window.
6. Health score: the real model (after the simulation); API.
7. Coverage weight in the pipeline: waiting for the current pipeline scripts (Round 52).
