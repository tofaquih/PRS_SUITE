#!/usr/bin/env bash
# All paths and settings for the pipeline, in one place.
# Every value can be overridden by setting the variable before running, e.g.
#   DR2_THRESHOLDS="0.8" bash run_pipeline.sh ...
# Lines marked CHOICE are decisions, not tool defaults. Change them here.
#
# GRCh37 and GRCh38 each run natively: an input is processed on its own build
# with that build's genome, weights, imputation panel and genetic map.

# ---- Folders (inside the container) ---------------------------------------
: "${APP_DIR:=/app}"
: "${REF_DIR:=$APP_DIR/reference}"
: "${WORK_ROOT:=$APP_DIR/data/work}"
: "${RESULTS_ROOT:=$APP_DIR/data/results}"

# Autosomes only (CHOICE, made early, kept). Weight-file variants on other
# chromosomes are marked "chromosome_not_used". Chromosome names (1 or chr1)
# follow each build's genome FASTA.
: "${CHROMS:=1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22}"

# ---- Reference files, by build (layout of ~/prs_estimate/reference) --------
# Genome FASTA (+ .fai). bwa index files next to it are needed only to align FASTQ.
: "${FASTA_GRCh37:=$REF_DIR/genome/human_g1k_v37.fasta}"
: "${FASTA_GRCh38:=$REF_DIR/genome/hg38.fa}"

# ---- Which PRS (nothing fixed here: typed on every run) ----------------------
# PRS_ID (REQUIRED, e.g. -e PRS_ID=PGS003866): the weight files are the files in
# WEIGHTS_DIR whose name contains PRS_ID; each file's build is read from its
# name (GRCh37 or GRCh38 in it). Any weight file works, PGS Catalog or not.
# If there is no file for the person's build, the other build's file is lifted.
: "${PRS_ID:=}"
: "${WEIGHTS_DIR:=$REF_DIR/prs_weights}"
# Weight-file columns. Empty = PGS Catalog names (hm_chr/hm_pos if present, else
# chr_name/chr_position; effect_allele; other_allele, or hm_inferOtherAllele when
# empty; effect_weight). For any other file name them, e.g. -e COL_CHR=CHR
# -e COL_POS=BP -e COL_EFFECT=A1 -e COL_OTHER=A2 -e COL_WEIGHT=BETA.
: "${COL_CHR:=}" "${COL_POS:=}" "${COL_EFFECT:=}" "${COL_OTHER:=}" "${COL_WEIGHT:=}"
export COL_CHR COL_POS COL_EFFECT COL_OTHER COL_WEIGHT

# Beagle imputation panels (bref3, one per chromosome; {CHR} = 1..22).
# (Written as [[ ]] || X=... because the } in {CHR} would end a ${X:=...} early.)
[[ -n ${PANEL_PATTERN_GRCh37:-} ]] || PANEL_PATTERN_GRCh37="$REF_DIR/imputation/panels/GRCh37/chr{CHR}.1kg.phase3.v5a.b37.bref3"
[[ -n ${PANEL_PATTERN_GRCh38:-} ]] || PANEL_PATTERN_GRCh38="$REF_DIR/imputation/panels/GRCh38/hgdp1kgp_chr{CHR}.bref3"

# Genetic maps, PLINK format, chromosome names matching each panel.
[[ -n ${MAP_PATTERN_GRCh37:-} ]] || MAP_PATTERN_GRCh37="$REF_DIR/imputation/genetic_maps/GRCh37/plink.chr{CHR}.GRCh37.map"
[[ -n ${MAP_PATTERN_GRCh38:-} ]] || MAP_PATTERN_GRCh38="$REF_DIR/imputation/genetic_maps/GRCh38/chr_in_chrom_field/plink.chrchr{CHR}.GRCh38.map"

# Chain files (Ensembl), used only to lift WEIGHT positions when a build's
# weight file is missing. The person's genotypes are never lifted.
: "${CHAIN_GRCh37_to_GRCh38:=$REF_DIR/chain_files/GRCh37_to_GRCh38.chain.gz}"
: "${CHAIN_GRCh38_to_GRCh37:=$REF_DIR/chain_files/GRCh38_to_GRCh37.chain.gz}"

# Reference population (PGS Catalog HGDP+1kGP PLINK 2 sets: .pgen/.pvar.zst/.psam).
# Used by 12_score_prs.sh: reference scores, allele frequencies, PCA, percentiles.
: "${REFPOP_GRCh37:=$REF_DIR/reference_population/hgdp_1kgp/GRCh37/GRCh37_HGDP+1kGP_ALL}"
: "${REFPOP_GRCh38:=$REF_DIR/reference_population/hgdp_1kgp/GRCh38/GRCh38_HGDP+1kGP_ALL}"
# Related people (PGS Catalog list); removed for the PCA only.
: "${REFPOP_KING_GRCh37:=$REF_DIR/reference_population/hgdp_1kgp/GRCh37/GRCh37_HGDP+1kGP.king.cutoff.out.id}"
: "${REFPOP_KING_GRCh38:=$REF_DIR/reference_population/hgdp_1kgp/GRCh38/GRCh38_HGDP+1kGP.king.cutoff.out.id}"
# Reference sets (user decision): ALL = everyone; other names = values of the label column.
: "${REFPOP_LABEL_COLUMN:=SuperPop}"
: "${REFPOP_SETS:=ALL MID}"

# ---- PCA for the PC adjustment (pgsc_calc settings, user decision) -----------
# High-LD regions excluded from the PCA (from pgsc_calc, commit 72ee54f).
: "${HIGH_LD_GRCh37:=$REF_DIR/pca/high-LD-regions-hg19-GRCh37.txt}"
: "${HIGH_LD_GRCh38:=$REF_DIR/pca/high-LD-regions-hg38-GRCh38.txt}"
: "${PCA_N:=10}"
# PCs in the PC adjustment fitted on a set's people (at most PCA_N; Round 49): ALL's
# number for FullAdj_* (fitted on ALL), MID's for MidEastOnlyAdj_MiddleEast.
: "${PCS_PER_SET:=ALL=10 MID=5}"
# Optional name added to the result folder (prs_fill -> prs_fill_RUN_TAG), so a
# rerun does not replace earlier results. Empty = no tag.
: "${RUN_TAG:=}"
# Before any 0/0 fill: WGS or exome (Round 53, user decision: variant count + header).
# Variant records of one person: WGS ~3.5-5 million, exome ~20-100 thousand.
: "${SEQTYPE_WGS_MIN_VARIANTS:=1000000}"
: "${SEQTYPE_EXOME_MAX_VARIANTS:=300000}"
# Exome (or unclear) input with the fill: the capture regions BED (fill only inside
# them). Empty = the run stops and asks for it.
: "${CAPTURE_BED:=}"
# CRAM made with another FASTA than ours (Round 53): its own reference sequences are
# fetched by checksum (htslib REF_PATH) from CRAM_REF_PATH and kept in CRAM_REF_CACHE.
: "${CRAM_REF_PATH:=https://www.ebi.ac.uk/ena/cram/md5/%s}"
: "${CRAM_REF_CACHE:=$REF_DIR/cram_ref_cache}"
# Which PRS methods to run and report (Round 74, user decision), a comma list, no
# spaces. The first of our methods listed is the main result of ours (the web page
# and compare_results.py show it first). Every one listed is in prs_result.json
# ("methods") or pgsc_result.json.
#   FullAdj_Global            ours: PC adjustment fitted on ALL reference people
#                             (PCS_PER_SET of ALL), ranked among ALL
#   FullAdj_MiddleEast        ours: the same adjustment (fitted on ALL), ranked among
#                             the Middle East people (MID)
#   Unadjusted_Global         ours: no PC adjustment, ranked among ALL
#   Unadjusted_MiddleEast     ours: no PC adjustment, ranked among MID
#   MidEastOnlyAdj_MiddleEast ours: PC adjustment fitted on MID's own people
#                             (PCS_PER_SET of MID), ranked among MID; for testing only
#   PGSC_EMP_NearestPop       the PGS Catalog method (pgsc_calc's steps with PGS
#                             Catalog's tools, pgsc_method.sh): empirical, ranked among
#                             the person's nearest population, no PC adjustment
# Global needs the reference set ALL, MiddleEast the set MID (REFPOP_SETS).
: "${METHODS:=FullAdj_Global,FullAdj_MiddleEast,PGSC_EMP_NearestPop}"
: "${PGSC_BIN:=/opt/conda/envs/pgscatalog/bin}"
export PGSC_BIN   # read by prepare_score_sites.py (pgscatalog-format)
: "${FRAPOSA_BIN:=/opt/conda/envs/fraposa/bin}"
: "${PGSC_MIN_OVERLAP:=0.75}"
# our method's match rate (Round 78): score variants used / all variants of the weight
# file (the count PGS Catalog uses for PGSC_MIN_OVERLAP). Below MATCH_WARN: a warning in
# the results and on the page; below MATCH_STOP: the run stops.
: "${MATCH_WARN:=0.75}"; export MATCH_WARN   # read by score_percentiles.py
: "${MATCH_STOP:=0.5}"
: "${PCA_GENO:=0.1}"
: "${PCA_MIND:=0.1}"
: "${PCA_MAF:=0.05}"
: "${PCA_HWE:=0.0001}"
: "${PCA_INDEP_PAIRWISE:=1000 50 0.05}"

# ---- Variants-only input (one person, no 0/0 in the file; e.g. WGS variant VCF)
# Score and PCA sites missing from the file are filled as 0/0, genome-wide.
#   auto = fill when the file has no 0/0 at all (one person)            (default)
#   yes  = always fill (a variants-only file that still has a few 0/0 records)
#   no   = never fill: score the file as it is (only its own variants)
# (user decisions Rounds 41, 47). Future to-do: exome, fill only inside CAPTURE_BED.
: "${FILL_HOM_REF:=auto}"

# ---- Programs ---------------------------------------------------------------
: "${BEAGLE_JAR:=/opt/beagle/beagle.jar}"
# Java memory for Beagle. Empty = Java's own default. Set e.g. "-Xmx8g" if needed.
: "${BEAGLE_JAVA_OPTS:=}"
: "${PRSICE_BIN:=/opt/prsice/PRSice_linux}"
# CPU threads for bwa, samtools and Beagle, and the number of pieces called at once
# for the whole-genome gVCF of a BAM/CRAM/FASTQ (Round 66/75). Set per run with
# -e THREADS=N or the THREADS column of jobs.txt; up to the number of cores speeds up
# the gVCF about N times.
: "${THREADS:=2}"
# The whole-genome gVCF is called in pieces of this many Mb (Round 75), so every
# thread stays busy until the end (whole chromosomes left threads idle while chr1 ran).
: "${GVCF_PIECE_MB:=10}"

# ---- Input build -------------------------------------------------------------
# Empty = detect the build automatically (the default).
# GRCh37 or GRCh38 = use this build (e.g. when the automatic check cannot tell);
# the automatic result is still recorded in input_info.json, with a warning if
# it disagrees. Added Round 39 at the user's request.
: "${INPUT_BUILD:=}"
export INPUT_BUILD   # read by the Python build check

# ---- FASTQ ------------------------------------------------------------------
# OPEN DECISION (user): which build FASTQ reads are aligned to, GRCh37 or GRCh38.
# Left empty on purpose: FASTQ jobs stop with a message until this is set.
# hg38.fa already has a bwa index; human_g1k_v37.fasta does not yet.
: "${FASTQ_ALIGN_BUILD:=}"

# ---- Imputation --------------------------------------------------------------
# no = do not impute (default, user decision Round 40). yes = impute.
# auto = impute VCF and PLINK input; skip for FASTQ/BAM.
: "${IMPUTE:=no}"
# CHOICE (from the plan): record both thresholds. Only imputed variants
# (INFO/IMP) are filtered; directly genotyped variants are kept.
# WARNING: with ONE sample, Beagle's DR2 reflects that person's own genotype,
# not imputation quality (tested: every confident homozygote gets DR2=0, every
# confident heterozygote DR2=1). See README "Open decisions" before relying on it.
: "${DR2_THRESHOLDS:=0.7 0.8}"

# ---- Harmonization (VCF and PLINK input only) -------------------------------
# A/T and C/G SNPs in VCF/PLINK input have unknown strand.
# no (default, user Round 57: score them in all analyses) = keep them, assumed on
# the forward strand (as pgscatalog-match --keep_ambiguous assumes): bcftools
# +fixref -m flip-all swaps REF/ALT (and the genotypes) where ALT is the FASTA base.
# yes = remove them.
# FASTQ/BAM input is never affected (genotyped directly on the reference strand).
: "${DROP_AMBIGUOUS:=no}"

# ---- Genotype quality (Round 71) ---------------------------------------------
# VCF/gVCF input: records whose FILTER is not PASS (or ".") are removed.
#   yes (default) = remove them; no = keep every record.
: "${VCF_REQUIRE_PASS:=yes}"
# A genotype with depth (FORMAT/DP) below MIN_DP or quality (FORMAT/GQ) below MIN_GQ is
# set to missing (scored from the reference frequency, never as 0/0), where the file has
# those fields (array files usually have neither: nothing changes for them).
# For reads (BAM/CRAM/FASTQ) the gVCF's 0/0 blocks are also split at MIN_DP, so a block's
# depth (its lowest) describes the sites inside it.
: "${MIN_DP:=10}"
: "${MIN_GQ:=20}"
# Reads used when calling BAM/CRAM/FASTQ: minimum mapping quality and base quality.
: "${CALL_MIN_MAPQ:=20}"
: "${CALL_MIN_BASEQ:=20}"

# ---- Weight files ---------------------------------------------------------------
# Rows that are not a plain additive weight (is_dominant, is_recessive, is_haplotype,
# is_diplotype, is_interaction, dosage_N_weight): stop (default) = the run stops;
# drop = they are left out (status non_additive_not_scored) and the rest is scored.
: "${NON_ADDITIVE:=stop}"
export NON_ADDITIVE

# ---- Sample QC ----------------------------------------------------------------
# Thresholds used to FLAG the result (qc.json, prs_result.json, the web page).
: "${QC_MAX_MISSING:=0.05}"          # paper's missingness limit (call rate at the sites)
: "${QC_MAX_HET_AB_OUTSIDE:=0.2}"    # heterozygous calls with ALT read fraction outside 0.25-0.75
                                     # (contamination / artefacts; needs FORMAT/AD)
: "${QC_MIN_MAPPED:=0.9}"            # reads: mapped fraction
: "${QC_MAX_DUPLICATES:=0.3}"        # reads: duplicate fraction
: "${QC_MIN_SITE_DEPTH:=$MIN_DP}"    # reads: median depth at the score and PCA sites
# Expected sex (male/female; empty = not checked): a different inferred sex is flagged
# (sample swap). Sex is inferred from chromosome X (VCF/gVCF) or X read depth (reads).
: "${EXPECTED_SEX:=}"
# warn (default) = flags are reported, the PRS is still made; stop = the run stops on a flag.
: "${QC_ACTION:=warn}"
