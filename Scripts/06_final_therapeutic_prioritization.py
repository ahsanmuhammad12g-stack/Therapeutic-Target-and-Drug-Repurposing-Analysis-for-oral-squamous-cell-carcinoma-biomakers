import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

BASE = r"C:\Users\Asif Computer\Documents\Bioinformatics projects\Project 3"

TARGET_FILE = os.path.join(
    BASE,
    "Results",
    "Therapeutic_Target_Assessment",
    "project3_priority_targets.csv"
)

TRACTABILITY_FILE = os.path.join(
    BASE,
    "Results",
    "Target_Druggability",
    "project3_actionable_target_shortlist.csv"
)

PATHWAY_FILE = os.path.join(
    BASE,
    "Results",
    "Pathway_Target_Drug_Integration",
    "project3_target_pathway_summary.csv"
)

DRUG_FILE = os.path.join(
    BASE,
    "Results",
    "Drug_Repurposing",
    "project3_drug_evidence_assessment.csv"
)

OUTDIR = os.path.join(
    BASE,
    "Results",
    "Final_Therapeutic_Prioritization"
)

os.makedirs(OUTDIR, exist_ok=True)

print("=" * 70)
print("PROJECT 3 — SCRIPT 06")
print("Final therapeutic target and drug candidate prioritization")
print("=" * 70)

# ------------------------------------------------------------
# 1. Load files
# ------------------------------------------------------------

for f in [TARGET_FILE, TRACTABILITY_FILE, PATHWAY_FILE, DRUG_FILE]:
    if not os.path.exists(f):
        raise FileNotFoundError(f"Missing input file:\n{f}")

targets = pd.read_csv(TARGET_FILE)
tractability = pd.read_csv(TRACTABILITY_FILE)
pathways = pd.read_csv(PATHWAY_FILE)
drugs = pd.read_csv(DRUG_FILE)

print("\nInput files loaded successfully.")
print(f"Priority targets: {len(targets)}")
print(f"Tractability records: {len(tractability)}")
print(f"Pathway records: {len(pathways)}")
print(f"Drug records: {len(drugs)}")

# ------------------------------------------------------------
# 2. Normalize gene symbols
# ------------------------------------------------------------

for df in [targets, tractability, pathways, drugs]:
    if "gene_symbol" in df.columns:
        df["gene_symbol"] = (
            df["gene_symbol"]
            .astype(str)
            .str.strip()
            .str.upper()
        )

# ------------------------------------------------------------
# 3. Select target evidence
# ------------------------------------------------------------

target_cols = [
    "gene_symbol",
    "project3_target_rank",
    "validation_strength",
    "ppi_hub",
    "network_rank",
    "target_evidence_score",
    "target_class"
]

target_cols = [c for c in target_cols if c in targets.columns]

target_df = targets[target_cols].copy()

# ------------------------------------------------------------
# 4. Select tractability evidence
# ------------------------------------------------------------

tract_cols = [
    "gene_symbol",
    "tractability_class",
    "small_molecule_tractable",
    "antibody_tractable",
    "tractability_evidence_score",
    "project3_target_actionability_score"
]

tract_cols = [c for c in tract_cols if c in tractability.columns]

tract_df = tractability[tract_cols].copy()

# ------------------------------------------------------------
# 5. Select pathway evidence
# ------------------------------------------------------------

path_cols = [
    "gene_symbol",
    "project3_pathway_count"
]

path_cols = [c for c in path_cols if c in pathways.columns]

path_df = pathways[path_cols].copy()

# ------------------------------------------------------------
# 6. Select pharmacological/drug evidence
# ------------------------------------------------------------

drug_cols = [
    "gene_symbol",
    "drug_count",
    "approved_drug_count",
    "clinical_candidate_count",
    "pharmacological_evidence_score",
    "project3_therapeutic_evidence_score",
    "therapeutic_evidence_class",
    "repurposing_status",
    "drug_association_score",
    "project3_drug_repurposing_score"
]

drug_cols = [c for c in drug_cols if c in drugs.columns]

drug_df = drugs[drug_cols].copy()

# ------------------------------------------------------------
# 7. Remove duplicate gene records where necessary
# ------------------------------------------------------------

target_df = target_df.drop_duplicates("gene_symbol")
tract_df = tract_df.drop_duplicates("gene_symbol")
path_df = path_df.drop_duplicates("gene_symbol")
drug_df = drug_df.drop_duplicates("gene_symbol")

# ------------------------------------------------------------
# 8. Merge all evidence
# ------------------------------------------------------------

final = target_df.merge(
    tract_df,
    on="gene_symbol",
    how="left"
)

final = final.merge(
    path_df,
    on="gene_symbol",
    how="left"
)

final = final.merge(
    drug_df,
    on="gene_symbol",
    how="left"
)

# ------------------------------------------------------------
# 9. Numeric cleanup
# ------------------------------------------------------------

numeric_cols = [
    "target_evidence_score",
    "tractability_evidence_score",
    "project3_target_actionability_score",
    "project3_pathway_count",
    "drug_count",
    "approved_drug_count",
    "clinical_candidate_count",
    "pharmacological_evidence_score",
    "project3_therapeutic_evidence_score",
    "drug_association_score",
    "project3_drug_repurposing_score",
    "network_rank"
]

for col in numeric_cols:
    if col in final.columns:
        final[col] = pd.to_numeric(
            final[col],
            errors="coerce"
        )

# Missing evidence = zero for scoring
score_cols = [
    "target_evidence_score",
    "tractability_evidence_score",
    "project3_target_actionability_score",
    "pharmacological_evidence_score",
    "project3_drug_repurposing_score"
]

for col in score_cols:
    if col in final.columns:
        final[col] = final[col].fillna(0)

if "project3_pathway_count" in final.columns:
    final["project3_pathway_count"] = (
        final["project3_pathway_count"]
        .fillna(0)
    )

# ------------------------------------------------------------
# 10. Normalize pathway evidence
# ------------------------------------------------------------

if "project3_pathway_count" in final.columns:
    max_pathways = final["project3_pathway_count"].max()

    if max_pathways > 0:
        final["pathway_evidence_score"] = (
            final["project3_pathway_count"] / max_pathways
        )
    else:
        final["pathway_evidence_score"] = 0.0
else:
    final["pathway_evidence_score"] = 0.0

# ------------------------------------------------------------
# 11. Network evidence
# ------------------------------------------------------------

if "ppi_hub" in final.columns:
    final["network_evidence_score"] = (
        final["ppi_hub"]
        .astype(str)
        .str.lower()
        .isin(["true", "1", "yes"])
        .astype(float)
    )
else:
    final["network_evidence_score"] = 0.0

# Add network rank contribution for PPI hubs
if "network_rank" in final.columns:
    hub_mask = final["network_rank"].notna()

    if hub_mask.any():
        ranks = final.loc[hub_mask, "network_rank"]
        max_rank = ranks.max()

        if max_rank > 0:
            final.loc[hub_mask, "network_rank_score"] = (
                1 - ((ranks - 1) / max_rank)
            )
        else:
            final.loc[hub_mask, "network_rank_score"] = 0

        final["network_rank_score"] = (
            final["network_rank_score"]
            .fillna(0)
        )

        final["network_evidence_score"] = (
            0.5 * final["network_evidence_score"]
            + 0.5 * final["network_rank_score"]
        )
    else:
        final["network_rank_score"] = 0.0
else:
    final["network_rank_score"] = 0.0

# ------------------------------------------------------------
# 12. Drug evidence score
# ------------------------------------------------------------

if "pharmacological_evidence_score" in final.columns:
    final["drug_evidence_score"] = (
        final["pharmacological_evidence_score"]
        .clip(0, 1)
    )
else:
    final["drug_evidence_score"] = 0.0

# ------------------------------------------------------------
# 13. Repurposing score
# ------------------------------------------------------------

if "project3_drug_repurposing_score" in final.columns:
    final["repurposing_evidence_score"] = (
        final["project3_drug_repurposing_score"]
        .fillna(0)
        .clip(0, 1)
    )
else:
    final["repurposing_evidence_score"] = 0.0

# ------------------------------------------------------------
# 14. Final integrated score
#
# Evidence weighting:
#
# 25% validated target evidence
# 15% network evidence
# 15% pathway evidence
# 15% tractability
# 15% pharmacological evidence
# 15% repurposing evidence
# ------------------------------------------------------------

final["final_integrated_evidence_score"] = (
    0.25 * final["target_evidence_score"]
    + 0.15 * final["network_evidence_score"]
    + 0.15 * final["pathway_evidence_score"]
    + 0.15 * final["tractability_evidence_score"]
    + 0.15 * final["drug_evidence_score"]
    + 0.15 * final["repurposing_evidence_score"]
)

final["final_integrated_evidence_score"] = (
    final["final_integrated_evidence_score"]
    .clip(0, 1)
)

# ------------------------------------------------------------
# 15. Therapeutic classification
# ------------------------------------------------------------

def classify(row):

    drug = row.get("drug_evidence_score", 0)
    pathway = row.get("pathway_evidence_score", 0)
    tract = row.get("tractability_evidence_score", 0)
    repurpose = row.get("repurposing_evidence_score", 0)
    score = row.get("final_integrated_evidence_score", 0)

    if (
        drug > 0
        and pathway > 0
        and tract > 0
        and repurpose > 0
        and score >= 0.75
    ):
        return "FINAL_THERAPEUTIC_CANDIDATE"

    if (
        pathway > 0
        and tract > 0
        and score >= 0.55
    ):
        return "HIGH_PRIORITY_TARGET"

    if (
        pathway > 0
        and score >= 0.40
    ):
        return "PATHWAY_SUPPORTED_TARGET"

    return "SECONDARY_TARGET"

final["final_therapeutic_class"] = final.apply(
    classify,
    axis=1
)

# ------------------------------------------------------------
# 16. Final ranking
# ------------------------------------------------------------

final = final.sort_values(
    "final_integrated_evidence_score",
    ascending=False
).reset_index(drop=True)

final["final_project3_rank"] = (
    np.arange(1, len(final) + 1)
)

# ------------------------------------------------------------
# 17. Drug candidate panel
# ------------------------------------------------------------

drug_panel = final[
    final["drug_evidence_score"] > 0
].copy()

if "repurposing_status" in drug_panel.columns:
    drug_panel["candidate_status"] = np.where(
        drug_panel["repurposing_status"]
        .astype(str)
        .str.contains(
            "REPURPOSING_CANDIDATE",
            case=False,
            na=False
        ),
        "REPURPOSING_CANDIDATE",
        "PHARMACOLOGICAL_CANDIDATE"
    )
else:
    drug_panel["candidate_status"] = (
        "PHARMACOLOGICAL_CANDIDATE"
    )

drug_panel = drug_panel.sort_values(
    "final_integrated_evidence_score",
    ascending=False
)

# ------------------------------------------------------------
# 18. Final target panel
# ------------------------------------------------------------

target_panel_cols = [
    "final_project3_rank",
    "gene_symbol",
    "validation_strength",
    "ppi_hub",
    "network_rank",
    "target_evidence_score",
    "tractability_class",
    "tractability_evidence_score",
    "project3_pathway_count",
    "pathway_evidence_score",
    "drug_count",
    "approved_drug_count",
    "clinical_candidate_count",
    "drug_evidence_score",
    "repurposing_evidence_score",
    "final_integrated_evidence_score",
    "final_therapeutic_class"
]

target_panel_cols = [
    c for c in target_panel_cols
    if c in final.columns
]

target_panel = final[target_panel_cols].copy()

# ------------------------------------------------------------
# 19. Save final files
# ------------------------------------------------------------

FINAL_TABLE = os.path.join(
    OUTDIR,
    "project3_final_integrated_therapeutic_prioritization.csv"
)

TARGET_PANEL = os.path.join(
    OUTDIR,
    "project3_final_therapeutic_target_panel.csv"
)

DRUG_PANEL = os.path.join(
    OUTDIR,
    "project3_final_drug_candidate_panel.csv"
)

target_panel.to_csv(
    TARGET_PANEL,
    index=False
)

drug_panel.to_csv(
    DRUG_PANEL,
    index=False
)

final.to_csv(
    FINAL_TABLE,
    index=False
)

# ------------------------------------------------------------
# 20. Create figure
# ------------------------------------------------------------

plot_df = final.head(10).copy()

plt.figure(figsize=(11, 7))

plt.barh(
    plot_df["gene_symbol"][::-1],
    plot_df["final_integrated_evidence_score"][::-1]
)

plt.xlabel("Final integrated evidence score")
plt.ylabel("Target")
plt.title(
    "Project 3 Final Therapeutic Target Prioritization"
)

plt.xlim(0, 1.05)
plt.tight_layout()

FIGURE = os.path.join(
    OUTDIR,
    "project3_final_therapeutic_prioritization.png"
)

plt.savefig(
    FIGURE,
    dpi=300,
    bbox_inches="tight"
)

plt.close()

# ------------------------------------------------------------
# 21. Summary
# ------------------------------------------------------------

candidate_count = (
    final["final_therapeutic_class"]
    .eq("FINAL_THERAPEUTIC_CANDIDATE")
    .sum()
)

high_priority_count = (
    final["final_therapeutic_class"]
    .eq("HIGH_PRIORITY_TARGET")
    .sum()
)

pathway_supported_count = (
    final["final_therapeutic_class"]
    .eq("PATHWAY_SUPPORTED_TARGET")
    .sum()
)

drug_supported_count = (
    final["drug_evidence_score"]
    > 0
).sum()

repurposing_count = (
    final["repurposing_evidence_score"]
    > 0
).sum()

summary_file = os.path.join(
    OUTDIR,
    "project3_final_therapeutic_prioritization_summary.txt"
)

with open(summary_file, "w", encoding="utf-8") as f:

    f.write(
        "PROJECT 3 — FINAL THERAPEUTIC PRIORITIZATION\n"
    )
    f.write("=" * 70 + "\n\n")

    f.write(
        f"Targets analyzed: {len(final)}\n"
    )

    f.write(
        f"Drug-supported targets: {drug_supported_count}\n"
    )

    f.write(
        f"Repurposing-supported targets: {repurposing_count}\n"
    )

    f.write(
        f"Final therapeutic candidates: {candidate_count}\n"
    )

    f.write(
        f"High-priority targets: {high_priority_count}\n"
    )

    f.write(
        f"Pathway-supported targets: {pathway_supported_count}\n\n"
    )

    f.write("FINAL RANKING\n")
    f.write("-" * 70 + "\n")

    for _, row in final.iterrows():

        f.write(
            f"{int(row['final_project3_rank'])}. "
            f"{row['gene_symbol']} | "
            f"score={row['final_integrated_evidence_score']:.4f} | "
            f"class={row['final_therapeutic_class']} | "
            f"pathways={int(row.get('project3_pathway_count', 0))} | "
            f"drugs={int(row.get('drug_count', 0))}\n"
        )

    f.write("\n")
    f.write(
        "Scientific interpretation:\n"
    )
    f.write(
        "Targets and drugs are computationally prioritized "
        "candidates. These results do not establish clinical "
        "efficacy against OSCC.\n"
    )

# ------------------------------------------------------------
# 22. Print results
# ------------------------------------------------------------

print("\n" + "=" * 70)
print("FINAL PROJECT 3 THERAPEUTIC PRIORITIZATION")
print("=" * 70)

print(
    final[
        [
            "final_project3_rank",
            "gene_symbol",
            "final_integrated_evidence_score",
            "final_therapeutic_class"
        ]
    ].to_string(index=False)
)

print("\nDrug-supported targets:", drug_supported_count)
print("Repurposing-supported targets:", repurposing_count)
print("Final therapeutic candidates:", candidate_count)

print("\nCreated files:")
print(FINAL_TABLE)
print(TARGET_PANEL)
print(DRUG_PANEL)
print(FIGURE)
print(summary_file)

print("\n" + "=" * 70)
print("PROJECT 3 — SCRIPT 06 COMPLETE")
print("=" * 70)