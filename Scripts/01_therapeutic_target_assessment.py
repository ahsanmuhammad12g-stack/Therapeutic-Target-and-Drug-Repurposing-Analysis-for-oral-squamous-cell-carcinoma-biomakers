from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt


# ============================================================
# PROJECT 3 — SCRIPT 01
# Therapeutic target assessment
# ============================================================

PROJECT = Path(__file__).resolve().parents[1]

INPUT_DIR = PROJECT / "Data" / "project2_input"

VALIDATION = INPUT_DIR / "Project2_validated_biomarker_summary.csv"
PPI = INPUT_DIR / "PPI_hub_genes.csv"
ENRICHMENT = INPUT_DIR / "functional_enrichment_results.csv"

OUTDIR = PROJECT / "Results" / "Therapeutic_Target_Assessment"
OUTDIR.mkdir(parents=True, exist_ok=True)


print("=" * 65)
print("PROJECT 3 — SCRIPT 01")
print("Therapeutic target assessment")
print("=" * 65)


# ------------------------------------------------------------
# 1. Check input files
# ------------------------------------------------------------

for file in [VALIDATION, PPI, ENRICHMENT]:

    if not file.exists():
        raise FileNotFoundError(
            f"Missing input file: {file}"
        )

print("\nAll Project 2 input files found.")


# ------------------------------------------------------------
# 2. Load Project 2 data
# ------------------------------------------------------------

validation = pd.read_csv(VALIDATION)
ppi = pd.read_csv(PPI)
enrichment = pd.read_csv(ENRICHMENT)

print("\nInput summary:")
print(f"Validation biomarkers: {len(validation)}")
print(f"PPI hub genes: {len(ppi)}")
print(f"Enrichment terms: {len(enrichment)}")


# ------------------------------------------------------------
# 3. Required gene column checks
# ------------------------------------------------------------

for name, df in [
    ("validation", validation),
    ("PPI", ppi)
]:

    if "gene_symbol" not in df.columns:
        raise ValueError(
            f"'gene_symbol' missing from {name} file.\n"
            f"Available columns: {list(df.columns)}"
        )


# ------------------------------------------------------------
# 4. Keep validated biomarkers
# ------------------------------------------------------------

if "validated" in validation.columns:

    validated = validation[
        validation["validated"]
        .astype(str)
        .str.lower()
        .isin(["true", "1", "yes"])
    ].copy()

else:

    validated = validation.copy()


print(
    f"\nValidated biomarkers entering Project 3: "
    f"{len(validated)}"
)


# ------------------------------------------------------------
# 5. Standardize gene symbols
# ------------------------------------------------------------

validated["gene_symbol"] = (
    validated["gene_symbol"]
    .astype(str)
    .str.upper()
    .str.strip()
)

ppi["gene_symbol"] = (
    ppi["gene_symbol"]
    .astype(str)
    .str.upper()
    .str.strip()
)


# ------------------------------------------------------------
# 6. Identify PPI hub genes
# ------------------------------------------------------------

hub_genes = set(
    ppi["gene_symbol"]
    .dropna()
    .unique()
)

validated["ppi_hub"] = (
    validated["gene_symbol"]
    .isin(hub_genes)
)


# ------------------------------------------------------------
# 7. Add network information
# ------------------------------------------------------------

ppi_columns = [
    "gene_symbol",
    "degree",
    "weighted_degree",
    "betweenness_centrality",
    "closeness_centrality",
    "network_rank"
]

ppi_columns = [
    c for c in ppi_columns
    if c in ppi.columns
]

ppi_subset = ppi[ppi_columns].drop_duplicates(
    subset=["gene_symbol"]
)

targets = validated.merge(
    ppi_subset,
    on="gene_symbol",
    how="left"
)


# ------------------------------------------------------------
# 8. Validation evidence score
# ------------------------------------------------------------

if "validation_strength" in targets.columns:

    strength = (
        targets["validation_strength"]
        .astype(str)
        .str.upper()
    )

else:

    strength = pd.Series(
        ["UNKNOWN"] * len(targets),
        index=targets.index
    )


validation_score_map = {
    "STRONG": 1.00,
    "MODERATE": 0.70,
    "DIRECTION_ONLY": 0.40,
    "NOT_REPLICATED": 0.00
}

targets["validation_evidence_score"] = (
    strength
    .map(validation_score_map)
    .fillna(0)
)


# ------------------------------------------------------------
# 9. Network evidence score
# ------------------------------------------------------------

if "network_rank" in targets.columns:

    max_rank = targets["network_rank"].max()

    if pd.notna(max_rank) and max_rank > 0:

        targets["network_evidence_score"] = (
            1
            - (
                targets["network_rank"] - 1
            ) / max_rank
        )

    else:

        targets["network_evidence_score"] = 0.0

else:

    targets["network_evidence_score"] = 0.0


# ------------------------------------------------------------
# 10. Hub evidence
# ------------------------------------------------------------

targets["hub_evidence_score"] = (
    targets["ppi_hub"]
    .astype(int)
)


# ------------------------------------------------------------
# 11. Effect-size evidence
# ------------------------------------------------------------

if "absolute_log2_difference" in targets.columns:

    effect = pd.to_numeric(
        targets["absolute_log2_difference"],
        errors="coerce"
    ).fillna(0)

elif "mean_log2_tumor_minus_normal" in targets.columns:

    effect = pd.to_numeric(
        targets["mean_log2_tumor_minus_normal"],
        errors="coerce"
    ).abs().fillna(0)

else:

    effect = pd.Series(
        [0.0] * len(targets),
        index=targets.index
    )


max_effect = effect.max()

if max_effect > 0:

    targets["effect_size_score"] = (
        effect / max_effect
    )

else:

    targets["effect_size_score"] = 0.0


# ------------------------------------------------------------
# 12. Integrated Project 3 target evidence score
# ------------------------------------------------------------
#
# IMPORTANT:
# This is NOT a druggability score.
#
# It summarizes evidence inherited from Project 2:
# validation + network importance + effect size.
#
# Druggability and pharmacological evidence will be assessed
# in later Project 3 scripts.
# ------------------------------------------------------------

targets["target_evidence_score"] = (
    0.50 * targets["validation_evidence_score"]
    + 0.30 * targets["network_evidence_score"]
    + 0.20 * targets["effect_size_score"]
)


# ------------------------------------------------------------
# 13. Preliminary therapeutic target classification
# ------------------------------------------------------------

def classify_target(row):

    validation_strength = str(
        row.get("validation_strength", "")
    ).upper()

    hub = bool(row.get("ppi_hub", False))

    score = float(
        row["target_evidence_score"]
    )

    if (
        validation_strength == "STRONG"
        and hub
        and score >= 0.70
    ):
        return "HIGH_EVIDENCE_TARGET"

    if (
        validation_strength in ["STRONG", "MODERATE"]
        and score >= 0.50
    ):
        return "PRIORITY_TARGET"

    return "SECONDARY_TARGET"


targets["target_class"] = targets.apply(
    classify_target,
    axis=1
)


# ------------------------------------------------------------
# 14. Rank targets
# ------------------------------------------------------------

targets = targets.sort_values(
    [
        "target_evidence_score",
        "network_rank",
        "absolute_log2_difference"
        if "absolute_log2_difference" in targets.columns
        else "target_evidence_score"
    ],
    ascending=[
        False,
        True,
        False
    ]
).reset_index(drop=True)

targets["project3_target_rank"] = (
    targets.index + 1
)


# ------------------------------------------------------------
# 15. Select final candidate target columns
# ------------------------------------------------------------

preferred_columns = [
    "project3_target_rank",
    "gene_symbol",
    "project1_direction",
    "validation_direction",
    "validation_strength",
    "validated",
    "fold_change_tumor_vs_normal",
    "FDR",
    "absolute_log2_difference",
    "ppi_hub",
    "degree",
    "weighted_degree",
    "betweenness_centrality",
    "closeness_centrality",
    "network_rank",
    "validation_evidence_score",
    "network_evidence_score",
    "hub_evidence_score",
    "effect_size_score",
    "target_evidence_score",
    "target_class"
]

preferred_columns = [
    c for c in preferred_columns
    if c in targets.columns
]

target_table = targets[preferred_columns].copy()


# ------------------------------------------------------------
# 16. Save complete therapeutic target table
# ------------------------------------------------------------

target_output = (
    OUTDIR
    / "project3_therapeutic_target_assessment.csv"
)

target_table.to_csv(
    target_output,
    index=False
)

print("\nTherapeutic target assessment saved:")
print(target_output)


# ------------------------------------------------------------
# 17. Save prioritized target shortlist
# ------------------------------------------------------------

shortlist = target_table[
    target_table["target_class"].isin(
        [
            "HIGH_EVIDENCE_TARGET",
            "PRIORITY_TARGET"
        ]
    )
].copy()

shortlist_output = (
    OUTDIR
    / "project3_priority_targets.csv"
)

shortlist.to_csv(
    shortlist_output,
    index=False
)

print("\nPriority target shortlist saved:")
print(shortlist_output)


# ------------------------------------------------------------
# 18. Create visualization
# ------------------------------------------------------------

plot_data = target_table.head(15).copy()

plot_data = plot_data.sort_values(
    "target_evidence_score",
    ascending=True
)

plt.figure(
    figsize=(11, 8)
)

plt.barh(
    plot_data["gene_symbol"],
    plot_data["target_evidence_score"]
)

plt.xlabel(
    "Integrated target evidence score"
)

plt.ylabel(
    "Gene"
)

plt.title(
    "Project 3 — Prioritized Therapeutic Target Candidates"
)

plt.grid(
    axis="x",
    alpha=0.25
)

plt.tight_layout()

figure_output = (
    OUTDIR
    / "project3_therapeutic_target_prioritization.png"
)

plt.savefig(
    figure_output,
    dpi=300,
    bbox_inches="tight"
)

plt.close()

print("\nFigure saved:")
print(figure_output)


# ------------------------------------------------------------
# 19. Save summary
# ------------------------------------------------------------

summary_output = (
    OUTDIR
    / "project3_target_assessment_summary.txt"
)

high = int(
    (
        target_table["target_class"]
        == "HIGH_EVIDENCE_TARGET"
    ).sum()
)

priority = int(
    (
        target_table["target_class"]
        == "PRIORITY_TARGET"
    ).sum()
)

secondary = int(
    (
        target_table["target_class"]
        == "SECONDARY_TARGET"
    ).sum()
)

hub_count = int(
    target_table["ppi_hub"].sum()
)


with open(
    summary_output,
    "w",
    encoding="utf-8"
) as f:

    f.write(
        "PROJECT 3 — THERAPEUTIC TARGET ASSESSMENT\n"
    )

    f.write("=" * 65 + "\n\n")

    f.write(
        "This analysis identifies preliminary therapeutic target "
        "candidates using evidence inherited from Project 2.\n\n"
    )

    f.write(
        "IMPORTANT: This score does not represent druggability "
        "or clinical efficacy. Pharmacological evidence and "
        "drug-target relationships will be assessed separately.\n\n"
    )

    f.write(
        f"Validated biomarkers assessed: {len(target_table)}\n"
    )

    f.write(
        f"PPI hub genes represented: {hub_count}\n"
    )

    f.write(
        f"High-evidence targets: {high}\n"
    )

    f.write(
        f"Priority targets: {priority}\n"
    )

    f.write(
        f"Secondary targets: {secondary}\n\n"
    )

    f.write(
        "Top preliminary therapeutic targets:\n"
    )

    for _, row in target_table.head(15).iterrows():

        f.write(
            f"{row['project3_target_rank']}. "
            f"{row['gene_symbol']} — "
            f"{row['target_class']} — "
            f"score={row['target_evidence_score']:.3f}\n"
        )


print("\nSummary saved:")
print(summary_output)


# ------------------------------------------------------------
# 20. Final terminal output
# ------------------------------------------------------------

print("\nTop Project 3 target candidates:")

display_columns = [
    "project3_target_rank",
    "gene_symbol",
    "validation_strength",
    "ppi_hub",
    "network_rank",
    "target_evidence_score",
    "target_class"
]

display_columns = [
    c for c in display_columns
    if c in target_table.columns
]

print(
    target_table[display_columns]
    .head(15)
    .to_string(index=False)
)

print("\nCreated files:")
print(target_output)
print(shortlist_output)
print(figure_output)
print(summary_output)

print("\n" + "=" * 65)
print("PROJECT 3 — SCRIPT 01 COMPLETE")
print("=" * 65)