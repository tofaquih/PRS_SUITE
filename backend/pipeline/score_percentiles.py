#!/usr/bin/env python3
"""PC adjustment, percentiles and risk bands for one person (step 8 of 12_score_prs.sh).

Raw scores: per tool (plink2, PRSice-2) and reference set, calculated with the set's
own allele frequencies (for missing genotypes). Then, per adjustment asked for
(ADJUST, Round 63; the first one is the main result):
  own   raw ~ intercept + PC1..PCk fitted on the set's own reference people, k per set
        from PCS_PER_SET, e.g. "ALL=10 MID=5" (user decision, Round 49)
  all   one fit on the ALL set's people (k = PCS_PER_SET of ALL), with the raw scores
        calculated with ALL's frequencies; the person is then ranked against the set's
        people on that same adjusted score (the method before Round 49)
  none  no PC adjustment: the raw score ranked against the set's people
then, for each:
  adjusted score = raw score - predicted score (person and reference people)
  z = (person adjusted - reference mean) / reference SD  (SD with n-1)
  percentile_z    = normal curve at z, x 100
  percentile_rank = % of the set's reference people with a LOWER adjusted score
  band for each percentile:
    very low  <= 10      low  > 10 to <= 20      normal  > 20 to < 80
    high      >= 80 to < 90                      very high  >= 90
  (a percentile exactly on a cutoff goes to the more extreme band)
Coverage-weighted result (Round 73, user decision), for every set and adjustment:
  W = sum |weight| of the variants scored with a called genotype / sum |weight| of
      every row of the weight file (score_used_counts.json; 1 = every variant measured)
  weighted z = W x z, so a person with part of the score measured is pulled toward
      the middle in proportion to the weight that is missing
  weighted percentile_z    = normal curve at the weighted z, x 100
  weighted percentile_rank = % of the set's reference people whose z is lower than
                             the weighted z; bands as above

Writes, into --dir:
  prs_result.json      per tool and set: the main adjustment's values (as before Round 63,
                       read by the web page and compare_results.py), "adjustment" (its
                       name) and "adjustments" (every one asked for)
  reference_scores.tsv tool set IID raw_score adjusted_score (main adjustment)
  reference_scores_by_adjustment.tsv  tool set adjustment IID raw_score adjusted_score
  pca_plot.tsv         who IID population PC1..PCn (reference people and the person)
"""
import argparse
import json
import math
import os
import sys

import numpy as np

BANDS = [  # (name, lower percentile, upper percentile); see band()
    ("very low", 0, 10), ("low", 10, 20), ("normal", 20, 80), ("high", 80, 90), ("very high", 90, 100)]
ADJUSTMENTS = ("own", "all", "none")
# plink2 writes scores with 6 significant digits: two tools agree when they differ by
# less than that rounding (relative 1e-5; Round 63, was an absolute 1e-6)
AGREE_REL = 1e-5


def read_table(path):
    """Whitespace table with a header; leading '#' removed from the header."""
    lines = [l.split() for l in open(path) if l.strip()]
    head = [h.lstrip("#") for h in lines[0]]
    return [dict(zip(head, r)) for r in lines[1:]]


def by_iid(path, col):
    return {r["IID"]: float(r[col]) for r in read_table(path)}


def band(p):
    if p <= 10:
        return "very low"
    if p <= 20:
        return "low"
    if p < 80:
        return "normal"
    if p < 90:
        return "high"
    return "very high"


def agree(a, b):
    return abs(a - b) <= AGREE_REL * max(abs(a), abs(b))


def placement(p_adj, ref_adj, w=None):
    """z, percentiles and bands of the person's adjusted score among the reference's."""
    if len(ref_adj) < 2:
        sys.exit(f"a reference set has {len(ref_adj)} people with scores: at least 2 are needed "
                 "(check REFPOP_SETS and the .psam label column)")
    mean, sd = float(ref_adj.mean()), float(ref_adj.std(ddof=1))
    if not sd > 0:
        sys.exit("the reference people's scores do not vary (SD 0): the person cannot be placed "
                 "(too few score variants matched?)")
    z = (p_adj - mean) / sd
    pct_z = 100 * 0.5 * (1 + math.erf(z / math.sqrt(2)))
    pct_rank = 100 * float(np.sum(ref_adj < p_adj)) / len(ref_adj)
    b_z, b_rank = band(pct_z), band(pct_rank)
    out = {"person_adjusted_score": p_adj, "reference_adjusted_mean": mean, "reference_adjusted_sd": sd,
           "z": z, "percentile_z": pct_z, "percentile_rank": pct_rank,
           "band_z": b_z, "band_rank": b_rank, "bands_disagree": b_z != b_rank}
    if w is not None:
        wz = w * z
        ref_z = (ref_adj - mean) / sd
        w_pz = 100 * 0.5 * (1 + math.erf(wz / math.sqrt(2)))
        w_pr = 100 * float(np.sum(ref_z < wz)) / len(ref_z)
        out["coverage_weighted"] = {"W": w, "z": wz, "percentile_z": w_pz, "percentile_rank": w_pr,
                                    "band_z": band(w_pz), "band_rank": band(w_pr)}
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", required=True, help="the PRS work folder")
    ap.add_argument("--variants", required=True, help="score_variants.<build>.tsv")
    ap.add_argument("--n-pcs", type=int, required=True, help="PCs computed by the PCA")
    ap.add_argument("--prs-info", required=True, help="prs_info.json")
    ap.add_argument("--pcs-per-set", required=True, help='e.g. "ALL=10 MID=5"')
    ap.add_argument("--adjust", required=True, help="comma list of own, all, none (first = main)")
    ap.add_argument("--psam", required=True, help="reference panel .psam (population labels)")
    ap.add_argument("--label-column", required=True, help="population column of the .psam")
    ap.add_argument("--sets", required=True, nargs="+", help="reference sets, e.g. ALL MID")
    ap.add_argument("--qc", help="qc.json of the input (sample QC and its flags, Round 71)")
    a = ap.parse_args()
    d, n_pcs, sets = a.dir, a.n_pcs, a.sets

    adjust = [x for x in a.adjust.split(",") if x]
    bad = [x for x in adjust if x not in ADJUSTMENTS]
    if not adjust or bad:
        sys.exit(f"--adjust '{a.adjust}': use one or more of {', '.join(ADJUSTMENTS)}")
    if "all" in adjust and "ALL" not in sets:
        sys.exit("adjustment 'all' needs the reference set ALL (REFPOP_SETS)")
    k_pcs = dict(x.split("=") for x in a.pcs_per_set.split())
    for s in sets:
        if s not in k_pcs or not 1 <= int(k_pcs[s]) <= n_pcs:
            sys.exit(f"PCS_PER_SET ('{a.pcs_per_set}') needs a number of PCs from 1 to {n_pcs} for set {s}")
    k_pcs = {s: int(k_pcs[s]) for s in sets}

    pc_cols = [f"PC{i}_AVG" for i in range(1, n_pcs + 1)]
    ref_pcs = {r["IID"]: [float(r[c]) for c in pc_cols] for r in read_table(f"{d}/proj_ref.sscore")}
    person_pcs = np.array([float(read_table(f"{d}/proj_person.sscore")[0][c]) for c in pc_cols])
    keep = {s: [l.strip() for l in open(f"{d}/set_{s}.keep") if l.strip()] for s in sets}
    for s in sets:
        if not [i for i in keep[s] if i in ref_pcs]:
            sys.exit(f"reference set {s} has no people with PCs (check REFPOP_SETS and the .psam label column)")

    # raw scores: tool -> set -> {"person": value, "ref": {IID: value}}
    raw = {"plink2": {}, "prsice2": {}}
    for s in sets:
        (pid, pl_person), = by_iid(f"{d}/plink2_person_{s}.sscore", "SCORE1_AVG").items()
        raw["plink2"][s] = {"person": pl_person, "ref": by_iid(f"{d}/plink2_ref_{s}.sscore", "SCORE1_AVG")}
        pr = by_iid(f"{d}/prsice_{s}.all_score", "Pt_1")   # the set's people and the person (Round 61)
        raw["prsice2"][s] = {"person": pr.pop(pid), "ref": pr}

    def design(iids, k):   # intercept + the first k PCs
        return np.column_stack([np.ones(len(iids)), np.array([ref_pcs[i][:k] for i in iids])])

    def fit(tool, s):
        """Fit raw ~ PCs on set s's people: (coefficients, r2, people, k)."""
        k = k_pcs[s]
        iids = [i for i in keep[s] if i in raw[tool][s]["ref"] and i in ref_pcs]
        y = np.array([raw[tool][s]["ref"][i] for i in iids])
        coef, *_ = np.linalg.lstsq(design(iids, k), y, rcond=None)
        resid = y - design(iids, k) @ coef
        r2 = 1 - np.sum(resid ** 2) / np.sum((y - y.mean()) ** 2)
        return coef, float(r2), iids, k

    def predict(coef, k, pcs):
        return float(np.concatenate([[1.0], pcs[:k]]) @ coef)

    counts = json.load(open(f"{d}/score_used_counts.json"))
    W = counts.get("coverage_weight_W")
    result = {"tools": {}}
    by_adj = []   # (tool, set, adjustment, IID, raw, adjusted)
    for tool in raw:
        tool_res = {"sets": {}}
        all_fit = fit(tool, "ALL") if "all" in adjust else None
        for s in sets:
            iids = [i for i in keep[s] if i in raw[tool][s]["ref"] and i in ref_pcs]
            entry = {"reference_people": len(iids), "person_raw_score": raw[tool][s]["person"], "adjustments": {}}
            for adj in adjust:
                if adj == "own":
                    coef, r2, fit_iids, k = fit(tool, s)
                    ref_raw = np.array([raw[tool][s]["ref"][i] for i in iids])
                    ref_adj = ref_raw - np.array([predict(coef, k, np.array(ref_pcs[i])) for i in iids])
                    p_raw = raw[tool][s]["person"]
                    p_adj = p_raw - predict(coef, k, person_pcs)
                    reg = {"fitted_on": s, "pcs": k, "n_people": len(fit_iids), "r2_score_on_pcs": r2,
                           "coefficients": [float(c) for c in coef]}
                elif adj == "all":
                    coef, r2, fit_iids, k = all_fit
                    ref_raw = np.array([raw[tool]["ALL"]["ref"][i] for i in iids])   # ALL frequencies
                    ref_adj = ref_raw - np.array([predict(coef, k, np.array(ref_pcs[i])) for i in iids])
                    p_raw = raw[tool]["ALL"]["person"]
                    p_adj = p_raw - predict(coef, k, person_pcs)
                    reg = {"fitted_on": "ALL", "pcs": k, "n_people": len(fit_iids), "r2_score_on_pcs": r2,
                           "coefficients": [float(c) for c in coef]}
                else:   # none
                    ref_raw = np.array([raw[tool][s]["ref"][i] for i in iids])
                    ref_adj = ref_raw
                    p_raw = raw[tool][s]["person"]
                    p_adj = p_raw
                    reg = None
                entry["adjustments"][adj] = {"person_raw_score": p_raw, "pc_regression": reg,
                                             **placement(p_adj, ref_adj, W)}
                by_adj += [(tool, s, adj, i, r, x) for i, r, x in zip(iids, ref_raw, ref_adj)]
            main_adj = adjust[0]
            m = entry["adjustments"][main_adj]
            entry.update({"adjustment": main_adj, "pc_regression": m["pc_regression"],
                          **{k: v for k, v in m.items() if k not in ("person_raw_score", "pc_regression")}})
            tool_res["sets"][s] = entry
        result["tools"][tool] = tool_res

    n_weight = sum(1 for _ in open(a.variants)) - 1
    n_usable = sum(1 for _ in open(f"{d}/score_all.tsv")) - 1
    n_used = sum(1 for _ in open(f"{d}/score_file.tsv")) - 1
    prune_in = sum(1 for _ in open(f"{d}/pca_prune.prune.in"))
    pca_people = sum(1 for _ in open(f"{d}/pca.eigenvec")) - 1
    run = json.load(open(f"{d}/run_info.json"))
    fill = {}
    for k in ("score", "pca"):
        if os.path.exists(f"{d}/fill_{k}.json"):
            fill[f"{k}_sites"] = json.load(open(f"{d}/fill_{k}.json"))
    notes = []
    if run["variants_only_input"] and not run["filled_0/0"]:
        notes.append("Variants-only input scored without the 0/0 fill: the score uses only sites "
                     "where the person carries a non-reference allele, and the PCA uses only those "
                     "sites too, so the PCs and the PC adjustment are biased.")
    qc = json.load(open(a.qc)) if a.qc and os.path.exists(a.qc) else None
    for f in (qc or {}).get("flags", []):
        notes.append(f"Sample QC flag: {f}.")
    sc = run.get("sequencing_check")
    if sc:
        where = (f"only inside the capture regions ({sc['fill_inside_capture_only']})"
                 if sc["fill_inside_capture_only"] else "at every missing site")
        notes.append(f"0/0 fill: input judged {sc['type']} ({sc['variant_records']} variant records; "
                     f"header says: {sc['header_says']}); filled {where}.")

    # where the person sits against each set on the PCs (outside its range: the set's own
    # fit extrapolates, LOG Round 62)
    labels = {r["IID"]: r.get(a.label_column, "") for r in read_table(a.psam)}
    pc_position = {}
    for s in sets:
        k = k_pcs[s]
        m = np.array([ref_pcs[i][:k] for i in keep[s] if i in ref_pcs])
        outside = [f"PC{j + 1}" for j in range(k) if not m[:, j].min() <= person_pcs[j] <= m[:, j].max()]
        pc_position[s] = {"pcs_checked": k, "outside_the_sets_range_on": outside,
                          "sd_from_set_mean": [round(float((person_pcs[j] - m[:, j].mean()) / m[:, j].std(ddof=1)), 2)
                                               for j in range(k)]}
        if outside and "own" in adjust:
            notes.append(f"Set {s}: the person is outside the range of its reference people on "
                         f"{', '.join(outside)}; adjustment 'own' for {s} extrapolates there.")

    pl = {s: result["tools"]["plink2"]["sets"][s]["person_raw_score"] for s in sets}
    pr = {s: result["tools"]["prsice2"]["sets"][s]["person_raw_score"] for s in sets}
    result = {
        "run": run,
        "prs": json.load(open(a.prs_info)),
        "adjustments_reported": adjust,
        **result,
        "input_fill": fill,
        "qc": qc,
        "variants": {"weight_file": n_weight, "usable": n_usable,
                     "selection": counts,
                     "used": n_used},
        "pca": {"pcs": n_pcs, "pcs_used_per_set": k_pcs, "variants": prune_in, "reference_people_unrelated": pca_people,
                "person_pcs": [float(x) for x in person_pcs], "person_position_per_set": pc_position},
        "bands": [{"band": b, "from_percentile": lo, "to_percentile": hi} for b, lo, hi in BANDS],
        "band_rule": "very low <= 10; low > 10 to <= 20; normal > 20 to < 80; high >= 80 to < 90; "
                     "very high >= 90 (a percentile exactly on a cutoff goes to the more extreme band)",
        "tools_agree_on_person_raw_score": {s: agree(pl[s], pr[s]) for s in sets},
        "coverage_weight": {"W": W, "weight_abs_measured": counts.get("weight_abs_measured"),
                            "weight_abs_total": counts.get("weight_abs_total"),
                            "rule": "W = sum |weight| of variants scored with a called genotype / sum |weight| "
                                    "of every weight-file row; weighted z = W x z"},
        "notes": notes,
    }
    json.dump(result, open(f"{d}/prs_result.json", "w"), indent=2)

    main_adj = adjust[0]
    with open(f"{d}/reference_scores.tsv", "w") as fm, open(f"{d}/reference_scores_by_adjustment.tsv", "w") as fa:
        fm.write("tool\tset\tIID\traw_score\tadjusted_score\n")
        fa.write("tool\tset\tadjustment\tIID\traw_score\tadjusted_score\n")
        for tool, s, adj, i, r, x in by_adj:
            fa.write(f"{tool}\t{s}\t{adj}\t{i}\t{r}\t{x}\n")
            if adj == main_adj:
                fm.write(f"{tool}\t{s}\t{i}\t{r}\t{x}\n")

    with open(f"{d}/pca_plot.tsv", "w") as fh:
        fh.write("who\tIID\tpopulation\t" + "\t".join(f"PC{i}" for i in range(1, n_pcs + 1)) + "\n")
        for i, v in ref_pcs.items():
            fh.write(f"reference\t{i}\t{labels.get(i, '')}\t" + "\t".join(str(x) for x in v) + "\n")
        fh.write("person\tperson\tperson\t" + "\t".join(str(float(x)) for x in person_pcs) + "\n")

    # a short summary on the screen (plink2; PRSice-2 must agree); everything is in prs_result.json
    for s in sets:
        for adj in adjust:
            r = result["tools"]["plink2"]["sets"][s]["adjustments"][adj]
            print(f"  {s:4} {adj:5} z {r['z']:+.2f}  percentile {r['percentile_rank']:5.1f} (rank) "
                  f"{r['percentile_z']:5.1f} (z)  band {r['band_rank']}", file=sys.stderr)
            cw = r.get("coverage_weighted")
            if cw:
                print(f"  {s:4} {adj:5} weighted (W {cw['W']:.3f}): z {cw['z']:+.2f}  percentile "
                      f"{cw['percentile_rank']:5.1f} (rank)  band {cw['band_rank']}", file=sys.stderr)
    ok = all(result["tools_agree_on_person_raw_score"].values())
    print(f"  PRSice-2 = plink2 on the raw score: {'yes' if ok else 'NO'}", file=sys.stderr)
    for n in notes:
        print(f"  note: {n}", file=sys.stderr)


if __name__ == "__main__":
    main()
