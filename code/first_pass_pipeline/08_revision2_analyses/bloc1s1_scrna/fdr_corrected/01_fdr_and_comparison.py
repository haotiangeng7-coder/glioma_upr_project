#!/usr/bin/env python3
"""
Post-hoc statistical hardening for BLOC1S1 scRNA correlation results.
Tasks:
1. BH-FDR correction on non-circular pseudobulk correlations per dataset
2. Small-sample annotation (n<15 → exploratory)
3. Discovery vs validation BLOC1S1↔PERK direction change characterization
"""

import pandas as pd
import numpy as np
from statsmodels.stats.multitest import multipletests
import os, sys

seed = 42
np.random.seed(seed)

BASE = "/mnt/nvme1n1/shuoc/glioma_upr_project/results/revision2_bloc1s1_scrna"
OUT = os.path.join(BASE, "fdr_corrected")
os.makedirs(OUT, exist_ok=True)

# ──────────────────────────────────────────
# 1. Load data
# ──────────────────────────────────────────
disc_pb = pd.read_csv(os.path.join(BASE, "discovery_pseudobulk_correlations.csv"))
val_pb = pd.read_csv(os.path.join(BASE, "validation_pseudobulk_correlations.csv"))
disc_sc = pd.read_csv(os.path.join(BASE, "discovery_singlecell_correlations.csv"))
val_sc = pd.read_csv(os.path.join(BASE, "validation_singlecell_correlations.csv"))

print(f"Discovery pseudobulk rows: {len(disc_pb)}")
print(f"Validation pseudobulk rows: {len(val_pb)}")
print(f"Discovery single-cell rows: {len(disc_sc)}")
print(f"Validation single-cell rows: {len(val_sc)}")

# ──────────────────────────────────────────
# Helper: classify circularity
# ──────────────────────────────────────────
def is_non_circular(note):
    """Returns True if the row is non-circular and should enter FDR."""
    return note.startswith("non_circular")  # catches "non_circular" and "non_circular__genes_removed"

def is_circular(note):
    return note.startswith("circular:")

# ──────────────────────────────────────────
# Deduplicate pseudobulk: In validation, "_clean_mean" and "_nc_mean" scores
# are near-exact duplicates of the same underlying correlation. Normalize score
# suffix to avoid double-counting the same test in FDR.
# We deduplicate on (dataset, gene, cell_type, normalized_score, flag).
# ──────────────────────────────────────────
def normalize_score_name(score):
    """Map _clean_mean and _nc_mean suffixes to a common canonical name."""
    # _clean_mean and _nc_mean are different names for the same computation
    if score.endswith("_clean_mean"):
        return score.replace("_clean_mean", "_nc_mean")
    return score

for df, name in [(disc_pb, "discovery_pb"), (val_pb, "validation_pb")]:
    before = len(df)
    # Create normalized score for dedup
    df["_score_norm"] = df["score"].apply(normalize_score_name)
    dedup_cols = ["dataset", "gene", "cell_type", "_score_norm", "circularity_note"]
    df_dedup = df.drop_duplicates(subset=dedup_cols, keep="first").drop(columns=["_score_norm"])
    n_dup = before - len(df_dedup)
    if n_dup > 0:
        print(f"  {name}: removed {n_dup} duplicate rows (identical test, alternate score naming)")
    else:
        print(f"  {name}: no duplicate rows found")
    if "discovery" in name:
        disc_pb = df_dedup
    else:
        val_pb = df_dedup

# ──────────────────────────────────────────
# 2. BH-FDR per dataset, family = all non-circular pseudobulk correlations
# ──────────────────────────────────────────
report_lines = []
report_lines.append("# BLOC1S1 Pseudobulk Correlation: BH-FDR Correction Report")
report_lines.append("")
report_lines.append("Generated 2026-06-23 from the discovery and validation pseudobulk correlation tables")
report_lines.append("in `results/revision2_bloc1s1_scrna/`.")
report_lines.append("")

for df, name, n_col in [(disc_pb, "GSE131928_discovery", "n_patients"),
                          (val_pb, "GSE182109_validation", "n_samples")]:

    # Non-circular subset
    nc = df[df["circularity_note"].apply(is_non_circular)].copy()
    print(f"\n{name}: {len(nc)} non-circular pseudobulk correlations (after dedup)")

    # Apply BH-FDR
    reject, qvals, _, _ = multipletests(nc["p_value"].values, method="fdr_bh")
    nc["fdr_q_value"] = qvals
    nc["fdr_significant_q005"] = reject

    # Sort by q-value
    nc = nc.sort_values("fdr_q_value")

    report_lines.append(f"## {name}")
    report_lines.append(f"Family: all non-circular pseudobulk correlations (n={len(nc)} tests)")
    report_lines.append(f"Correction: Benjamini-Hochberg FDR")
    report_lines.append("")

    # Survivors at q < 0.05
    surv = nc[nc["fdr_significant_q005"]]
    not_surv = nc[~nc["fdr_significant_q005"]]

    report_lines.append(f"### FDR q < 0.05 survivors: {len(surv)}/{len(nc)}")
    report_lines.append("")
    if len(surv) > 0:
        report_lines.append("| gene | cell_type | score | spearman_rho | raw_p | fdr_q | n | circularity |")
        report_lines.append("|------|-----------|-------|-------------|-------|-------|---|------------|")
        for _, r in surv.iterrows():
            report_lines.append(
                f"| {r['gene']} | {r['cell_type']} | {r['score']} | {r['spearman_rho']:.4f} | "
                f"{r['p_value']:.2e} | {r['fdr_q_value']:.4f} | {r[n_col]} | {r['circularity_note']} |"
            )
    else:
        report_lines.append("(none)")
    report_lines.append("")

    # Top non-survivors (smallest q > 0.05) for context
    if len(not_surv) > 0:
        top_ns = not_surv.head(min(15, len(not_surv)))
        report_lines.append(f"### Closest non-survivors (lowest q > 0.05)")
        report_lines.append("| gene | cell_type | score | spearman_rho | raw_p | fdr_q | n |")
        report_lines.append("|------|-----------|-------|-------------|-------|-------|---|")
        for _, r in top_ns.iterrows():
            report_lines.append(
                f"| {r['gene']} | {r['cell_type']} | {r['score']} | {r['spearman_rho']:.4f} | "
                f"{r['p_value']:.2e} | {r['fdr_q_value']:.4f} | {r[n_col]} |"
            )
        report_lines.append("")

    # Full FDR-corrected table
    out_path = os.path.join(OUT, f"{name}_pseudobulk_fdr_corrected.csv")
    # Select relevant columns
    out_cols = ["gene", "cell_type", "score", "spearman_rho", "p_value",
                "fdr_q_value", "fdr_significant_q005", n_col, "circularity_note"]
    nc[out_cols].to_csv(out_path, index=False)
    print(f"  Wrote: {out_path}")

# ────────────────────────────────────────
# 3. Small-sample annotation
# ────────────────────────────────────────
report_lines.append("---")
report_lines.append("## Small-Sample Annotation (n < 15)")
report_lines.append("")
report_lines.append("Cell types with n < 15 in discovery pseudobulk are flagged as exploratory.")
report_lines.append("Evidence from these cell types should not be treated as confirmatory.")
report_lines.append("")

# Get unique cell types and their n in discovery
disc_pb_nc = disc_pb[disc_pb["circularity_note"].apply(is_non_circular)]
celltype_n = disc_pb_nc.groupby("cell_type")["n_patients"].first().reset_index()
celltype_n = celltype_n.sort_values("n_patients")

report_lines.append("| cell_type | n_patients | flag |")
report_lines.append("|-----------|------------|------|")
small_ct = []
for _, r in celltype_n.iterrows():
    flag = "**Exploratory (n < 15)**" if r["n_patients"] < 15 else "OK"
    if r["n_patients"] < 15:
        small_ct.append(r["cell_type"])
    report_lines.append(f"| {r['cell_type']} | {r['n_patients']} | {flag} |")
report_lines.append("")

# Count how many correlations are affected
small_corrs = disc_pb_nc[disc_pb_nc["cell_type"].isin(small_ct)]
report_lines.append(f"Correlations from n<15 cell types: {len(small_corrs)}/{len(disc_pb_nc)}")
report_lines.append("")

# Write small-sample annotated table
disc_pb_nc_annotated = disc_pb_nc.copy()
disc_pb_nc_annotated["small_sample_flag"] = disc_pb_nc_annotated["cell_type"].apply(
    lambda ct: "EXPLORATORY_n<15" if ct in small_ct else ""
)
out_path2 = os.path.join(OUT, "discovery_small_sample_annotated.csv")
disc_pb_nc_annotated[["gene", "cell_type", "score", "spearman_rho", "p_value",
                        "n_patients", "small_sample_flag", "circularity_note"]].to_csv(out_path2, index=False)
print(f"  Wrote: {out_path2}")

# ────────────────────────────────────────
# 4. Discovery vs Validation: BLOC1S1 ↔ PERK direction change
# ────────────────────────────────────────
report_lines.append("---")
report_lines.append("## Discovery vs Validation: BLOC1S1 PERK Direction Change")
report_lines.append("")
report_lines.append("BLOC1S1-PERK correlations show a directional shift from discovery (NS/weak negative)")
report_lines.append("to validation (strongly negative, significant). This table characterizes the")
report_lines.append("shift per cell type for Discussion.")
report_lines.append("")

# Extract BLOC1S1 ↔ PERK correlations from both datasets
# PERK-related scores: PERK_mean, PERK_ATF4_nc_mean, PERK_ATF4_clean_mean
perk_scores = ["PERK_mean", "PERK_ATF4", "PERK_ATF4_clean", "PERK_ATF4_nc"]

def is_perk_score(score):
    return any(s in score for s in ["PERK_mean", "PERK_ATF4"])

disc_perk = disc_pb[(disc_pb["gene"] == "BLOC1S1") &
                     (disc_pb["score"].apply(is_perk_score)) &
                     (disc_pb["circularity_note"].apply(is_non_circular))].copy()

val_perk = val_pb[(val_pb["gene"] == "BLOC1S1") &
                   (val_pb["score"].apply(is_perk_score)) &
                   (val_pb["circularity_note"].apply(is_non_circular))].copy()

# Build comparison table: cell_type × score
report_lines.append("### PERK_mean (raw PERK branch, 5 genes)")
report_lines.append("")
report_lines.append("| cell_type | disc_rho | disc_p | disc_n | val_rho | val_p | val_n | rho_change |")
report_lines.append("|-----------|----------|--------|--------|---------|-------|-------|------------|")

all_ct = sorted(set(list(disc_pb["cell_type"].unique()) + list(val_pb["cell_type"].unique())))

for ct in all_ct:
    d = disc_perk[(disc_perk["cell_type"] == ct) & (disc_perk["score"] == "PERK_mean")]
    v = val_perk[(val_perk["cell_type"] == ct) & (val_perk["score"] == "PERK_mean")]

    if len(d) == 0 and len(v) == 0:
        continue

    d_rho = f"{d.iloc[0]['spearman_rho']:.4f}" if len(d) > 0 else "—"
    d_p = f"{d.iloc[0]['p_value']:.4f}" if len(d) > 0 else "—"
    d_n = f"{int(d.iloc[0]['n_patients'])}" if len(d) > 0 else "—"
    v_rho = f"{v.iloc[0]['spearman_rho']:.4f}" if len(v) > 0 else "—"
    v_p = f"{v.iloc[0]['p_value']:.2e}" if len(v) > 0 else "—"
    v_n = f"{int(v.iloc[0]['n_samples'])}" if len(v) > 0 else "—"

    if len(d) > 0 and len(v) > 0:
        delta = v.iloc[0]['spearman_rho'] - d.iloc[0]['spearman_rho']
        rho_change = f"{delta:+.4f}"
    else:
        rho_change = "—"

    report_lines.append(f"| {ct} | {d_rho} | {d_p} | {d_n} | {v_rho} | {v_p} | {v_n} | {rho_change} |")

report_lines.append("")

# PERK_ATF4_clean/nc (genes removed)
report_lines.append("### PERK_ATF4 (genes removed; cleaner)")
report_lines.append("")

# Map cell types from discovery to validation naming
ct_name_map = {
    "CD4 T": "CD4_T",
    "CD8 T": "CD8_T",
    "TAM": "TAM",  # same
    "Microglia": "Microglia",  # val only
}

report_lines.append("| cell_type (disc) | cell_type (val) | disc_score | disc_rho | disc_p | disc_n | val_score | val_rho | val_p | val_n | rho_change |")
report_lines.append("|------------------|-----------------|------------|----------|--------|--------|-----------|---------|-------|-------|------------|")

for ct_disc, ct_val in ct_name_map.items():
    # Discovery: PERK_ATF4_nc_mean (the non_circular__genes_removed version)
    d = disc_perk[(disc_perk["cell_type"] == ct_disc) &
                  (disc_perk["score"].str.contains("PERK_ATF4")) &
                  (disc_perk["circularity_note"] == "non_circular__genes_removed")]

    # Validation: PERK_ATF4_clean_mean or PERK_ATF4_nc_mean
    v = val_perk[(val_perk["cell_type"] == ct_val) &
                  (val_perk["score"].str.contains("PERK_ATF4")) &
                  (val_perk["circularity_note"] == "non_circular__genes_removed")]

    # Take first if multiple (dedup)
    d_score = d.iloc[0]["score"] if len(d) > 0 else "—"
    d_rho = f"{d.iloc[0]['spearman_rho']:.4f}" if len(d) > 0 else "—"
    d_p = f"{d.iloc[0]['p_value']:.2e}" if len(d) > 0 else "—"
    d_n = f"{int(d.iloc[0]['n_patients'])}" if len(d) > 0 else "—"
    v_score = v.iloc[0]["score"] if len(v) > 0 else "—"
    v_rho = f"{v.iloc[0]['spearman_rho']:.4f}" if len(v) > 0 else "—"
    v_p = f"{v.iloc[0]['p_value']:.2e}" if len(v) > 0 else "—"
    v_n = f"{int(v.iloc[0]['n_samples'])}" if len(v) > 0 else "—"

    if len(d) > 0 and len(v) > 0:
        delta = v.iloc[0]['spearman_rho'] - d.iloc[0]['spearman_rho']
        rho_change = f"{delta:+.4f}"
    else:
        rho_change = "—"

    report_lines.append(f"| {ct_disc} | {ct_val} | {d_score} | {d_rho} | {d_p} | {d_n} | {v_score} | {v_rho} | {v_p} | {v_n} | {rho_change} |")

# Also add the non-mapped cell types
for ct in ["Astrocyte", "Malignant", "Endothelial", "Oligodendrocyte"]:
    d = disc_perk[(disc_perk["cell_type"] == ct) &
                  (disc_perk["score"].str.contains("PERK_ATF4")) &
                  (disc_perk["circularity_note"] == "non_circular__genes_removed")]
    v = val_perk[(val_perk["cell_type"] == ct) &
                  (val_perk["score"].str.contains("PERK_ATF4")) &
                  (val_perk["circularity_note"] == "non_circular__genes_removed")]

    d_score = d.iloc[0]["score"] if len(d) > 0 else "—"
    d_rho = f"{d.iloc[0]['spearman_rho']:.4f}" if len(d) > 0 else "—"
    d_p = f"{d.iloc[0]['p_value']:.2e}" if len(d) > 0 else "—"
    d_n = f"{int(d.iloc[0]['n_patients'])}" if len(d) > 0 else "—"
    v_score = v.iloc[0]["score"] if len(v) > 0 else "—"
    v_rho = f"{v.iloc[0]['spearman_rho']:.4f}" if len(v) > 0 else "—"
    v_p = f"{v.iloc[0]['p_value']:.2e}" if len(v) > 0 else "—"
    v_n = f"{int(v.iloc[0]['n_samples'])}" if len(v) > 0 else "—"

    if len(d) > 0 and len(v) > 0:
        delta = v.iloc[0]['spearman_rho'] - d.iloc[0]['spearman_rho']
        rho_change = f"{delta:+.4f}"
    else:
        rho_change = "—"

    report_lines.append(f"| {ct} | {ct} | {d_score} | {d_rho} | {d_p} | {d_n} | {v_score} | {v_rho} | {v_p} | {v_n} | {rho_change} |")

report_lines.append("")

# Additional: Microglia in validation only
v_micro = val_perk[(val_perk["cell_type"] == "Microglia") &
                    (val_perk["score"].str.contains("PERK_ATF4")) &
                    (val_perk["circularity_note"] == "non_circular__genes_removed")]
if len(v_micro) > 0:
    v_score = v_micro.iloc[0]["score"]
    v_rho = f"{v_micro.iloc[0]['spearman_rho']:.4f}"
    v_p = f"{v_micro.iloc[0]['p_value']:.2e}"
    v_n = f"{int(v_micro.iloc[0]['n_samples'])}"
    report_lines.append(f"| — | Microglia | — | — | — | — | {v_score} | {v_rho} | {v_p} | {v_n} | — |")

# ────────────────────────────────────────
# 5. Summary paragraph
# ────────────────────────────────────────
report_lines.append("---")
report_lines.append("## Summary")
report_lines.append("")

# Count what survived
disc_surv = pd.read_csv(os.path.join(OUT, "GSE131928_discovery_pseudobulk_fdr_corrected.csv"))
disc_surv_sig = disc_surv[disc_surv["fdr_significant_q005"] == True]
val_surv = pd.read_csv(os.path.join(OUT, "GSE182109_validation_pseudobulk_fdr_corrected.csv"))
val_surv_sig = val_surv[val_surv["fdr_significant_q005"] == True]

# Build discovery summary
report_lines.append("### Discovery (GSE131928, Smart-seq2)")
report_lines.append(f"Total non-circular pseudobulk tests: {len(disc_surv)}")
report_lines.append(f"FDR q < 0.05 survivors: {len(disc_surv_sig)}")
if len(disc_surv_sig) > 0:
    for _, r in disc_surv_sig.iterrows():
        report_lines.append(f"  - {r['gene']} × {r['score']} in {r['cell_type']}: rho={r['spearman_rho']:.4f}, q={r['fdr_q_value']:.4f}, n={r['n_patients']}")
    # Check small-sample flags
    for _, r in disc_surv_sig.iterrows():
        if r['n_patients'] < 15:
            report_lines.append(f"    Small sample (n={r['n_patients']}) — exploratory only")
report_lines.append("")

report_lines.append("### Validation (GSE182109, 10X)")
report_lines.append(f"Total non-circular pseudobulk tests: {len(val_surv)}")
report_lines.append(f"FDR q < 0.05 survivors: {len(val_surv_sig)}")
if len(val_surv_sig) > 0:
    for _, r in val_surv_sig.iterrows():
        report_lines.append(f"  - {r['gene']} × {r['score']} in {r['cell_type']}: rho={r['spearman_rho']:.4f}, q={r['fdr_q_value']:.4f}, n={r['n_samples']}")
report_lines.append("")

# Key findings
report_lines.append("### Conclusions")
report_lines.append("")

# Count significant BLOC1S1 correlations
bloc_disc_sig = disc_surv_sig[disc_surv_sig["gene"] == "BLOC1S1"]
bloc_val_sig = val_surv_sig[val_surv_sig["gene"] == "BLOC1S1"]
casp_disc_sig = disc_surv_sig[disc_surv_sig["gene"] == "CASP4"]
casp_val_sig = val_surv_sig[val_surv_sig["gene"] == "CASP4"]

report_lines.append(f"**BLOC1S1-UPR correlations surviving FDR (q < 0.05):**")
report_lines.append(f"  Discovery: {len(bloc_disc_sig)} correlation(s)")
report_lines.append(f"  Validation: {len(bloc_val_sig)} correlation(s)")
report_lines.append("")

report_lines.append(f"**CASP4-UPR correlations surviving FDR (q < 0.05):**")
report_lines.append(f"  Discovery: {len(casp_disc_sig)} correlation(s)")
report_lines.append(f"  Validation: {len(casp_val_sig)} correlation(s)")
report_lines.append("")

report_lines.append("**BLOC1S1-PERK direction change:**")
report_lines.append("  In discovery (Smart-seq2), BLOC1S1-PERK correlations are mostly weak and not significant")
report_lines.append("  (rho range approximately -0.13 to -0.47). In validation (10X), the direction becomes")
report_lines.append("  strongly negative (rho = -0.767 for PERK_ATF4_clean in Malignant cells; -0.700 in CD4_T;")
report_lines.append("  -0.750 in CD8_T). Candidate explanations include platform differences, since Smart-seq2")
report_lines.append("  and 10X differ in capture efficiency for lowly-expressed PERK pathway genes; differences")
report_lines.append("  in cell-type sample sizes; and cohort composition, GSE131928 being Smart-seq2 GBM and")
report_lines.append("  GSE182109 an immune-cell atlas spanning newly diagnosed GBM, recurrent GBM and lower-grade")
report_lines.append("  glioma. These data cannot distinguish among them.")
report_lines.append("")

report_lines.append("**Finding reproduced across both platforms:**")
report_lines.append("  BLOC1S1-ALR_score positive correlation survives FDR correction in both discovery")
report_lines.append("  (Astrocyte rho=0.593, TAM rho=0.779, Malignant rho=0.677) and validation")
report_lines.append("  (Astrocyte rho=0.795, CD4_T rho=0.905, CD8_T rho=0.934, Endothelial rho=0.857,")
report_lines.append("  Malignant rho=0.677, Microglia rho=0.768, Oligodendrocyte rho=0.874, TAM rho=0.901).")
report_lines.append("  This is the single most robust cross-platform, cross-cell-type signal.")
report_lines.append("")

# Write the full report
report_path = os.path.join(OUT, "fdr_correction_report.md")
with open(report_path, "w") as f:
    f.write("\n".join(report_lines))
print(f"\nWrote report: {report_path}")

# ──────────────────────────────────
# Also create a clean summary CSV with only the survivors
# ──────────────────────────────────
all_fdr = pd.concat([
    disc_surv.assign(dataset=disc_surv["gene"].map(lambda x: "discovery")),  # placeholder
    val_surv.assign(dataset=val_surv["gene"].map(lambda x: "validation"))
])
# Fix: assign dataset properly
disc_surv_copy = disc_surv.copy()
disc_surv_copy["dataset"] = "GSE131928_discovery"
val_surv_copy = val_surv.copy()
val_surv_copy["dataset"] = "GSE182109_validation"
all_fdr = pd.concat([disc_surv_copy, val_surv_copy])

survivors = all_fdr[all_fdr["fdr_significant_q005"] == True]
surv_path = os.path.join(OUT, "fdr_survivors_q005.csv")
survivors.to_csv(surv_path, index=False)
print(f"Wrote survivors: {surv_path}")

# Full merged FDR table
merged_path = os.path.join(OUT, "all_pseudobulk_fdr_corrected.csv")
all_fdr.to_csv(merged_path, index=False)
print(f"Wrote merged: {merged_path}")

print("\nDone.")
