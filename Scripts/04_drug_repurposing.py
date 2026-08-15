from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt


# ============================================================
# PROJECT 3 — SCRIPT 04
# Drug repurposing and pharmacological evidence assessment
# ============================================================

PROJECT = Path(__file__).resolve().parents[1]

INPUT = (
    PROJECT
    / "Results"
    / "Gene_Drug_Interactions"
    / "project3_corrected_target_drug_summary.csv"
)

OUTDIR = (
    PROJECT
    / "Results"
    / "Drug_Repurposing"
)

OUTDIR.mkdir(parents=True, exist_ok=True)


print("=" * 70)
print("PROJECT 3 — SCRIPT 04")
print("Drug repurposing and pharmacological evidence assessment")
print("=" * 70)


# ------------------------------------------------------------
# 1. Check input
# ------------------------------------------------------------

if not INPUT.exists():
    raise FileNotFoundError(
        f"Missing Script 03B input file:\n{INPUT}"
    )

print("\nInput file:")
print(INPUT)


# ------------------------------------------------------------
# 2. Load corrected ChEMBL results
# ------------------------------------------------------------

df = pd.read_csv(INPUT)

print(f"\nTargets loaded: {len(df)}")


required_columns = [
    "gene_symbol",
    "drug_count",
    "pharmacological_evidence_score",
    "therapeutic_evidence_class",
]

missing = [
    col for col in required_columns
    if col not in df.columns
]

if missing:
    raise ValueError(
        f"Missing required columns: {missing}"
    )


# ------------------------------------------------------------
# 3. Clean data
# ------------------------------------------------------------

df["gene_symbol"] = (
    df["gene_symbol"]
    .astype(str)
    .str.strip()
)

df["drug_count"] = pd.to_numeric(
    df["drug_count"],
    errors="coerce"
).fillna(0)

df["pharmacological_evidence_score"] = pd.to_numeric(
    df["pharmacological_evidence_score"],
    errors="coerce"
).fillna(0)

df["therapeutic_evidence_class"] = (
    df["therapeutic_evidence_class"]
    .astype(str)
)


# ------------------------------------------------------------
# 4. Identify targets with direct pharmacological evidence
# ------------------------------------------------------------

df["direct_pharmacological_evidence"] = (
    df["drug_count"] > 0
)

df["direct_target_drug_evidence"] = (
    df["therapeutic_evidence_class"]
    == "CHEMBL_MECHANISM_EVIDENCE"
)


# ------------------------------------------------------------
# 5. Evidence classification
# ------------------------------------------------------------

def classify_evidence(row):

    drugs = row["drug_count"]
    pharm = row["pharmacological_evidence_score"]
    gene = row["gene_symbol"]

    if drugs > 0 and pharm > 0:

        return "DIRECT_PHARMACOLOGICAL_EVIDENCE"

    if (
        row["therapeutic_evidence_class"]
        == "NO_CHEMBL_MECHANISM_IDENTIFIED"
    ):

        return "TARGET_PRIORITY_WITHOUT_IDENTIFIED_DRUG_EVIDENCE"

    if (
        row["therapeutic_evidence_class"]
        == "NO_GENE_SPECIFIC_DRUG_EVIDENCE"
    ):

        return "NO_GENE_SPECIFIC_DRUG_EVIDENCE"

    return "LIMITED_EVIDENCE"


df["drug_evidence_class"] = df.apply(
    classify_evidence,
    axis=1
)


# ------------------------------------------------------------
# 6. Repurposing eligibility
# ------------------------------------------------------------

def repurposing_status(row):

    if (
        row["drug_count"] > 0
        and row["pharmacological_evidence_score"] > 0
    ):
        return "REPURPOSING_CANDIDATE"

    if row["drug_evidence_class"] == (
        "TARGET_PRIORITY_WITHOUT_IDENTIFIED_DRUG_EVIDENCE"
    ):
        return "NO_CURRENT_DRUG_ASSOCIATION_IDENTIFIED"

    if row["drug_evidence_class"] == (
        "NO_GENE_SPECIFIC_DRUG_EVIDENCE"
    ):
        return "GENE_SPECIFIC_MAPPING_REQUIRED"

    return "INSUFFICIENT_EVIDENCE"


df["repurposing_status"] = df.apply(
    repurposing_status,
    axis=1
)


# ------------------------------------------------------------
# 7. Drug evidence score
# ------------------------------------------------------------

max_drugs = df["drug_count"].max()

if max_drugs > 0:

    df["drug_association_score"] = (
        df["drug_count"] / max_drugs
    )

else:

    df["drug_association_score"] = 0.0


# Combined pharmacological evidence score

df["project3_drug_repurposing_score"] = (
    0.60 * df["pharmacological_evidence_score"]
    +
    0.40 * df["drug_association_score"]
)


# ------------------------------------------------------------
# 8. Scientific interpretation
# ------------------------------------------------------------

def interpretation(row):

    if row["repurposing_status"] == "REPURPOSING_CANDIDATE":

        return (
            "Existing pharmacological associations were identified "
            "and may warrant further investigation for repurposing."
        )

    if row["repurposing_status"] == (
        "NO_CURRENT_DRUG_ASSOCIATION_IDENTIFIED"
    ):

        return (
            "The target remains biologically prioritized, but no "
            "direct ChEMBL mechanism association was identified "
            "in the current analysis."
        )

    if row["repurposing_status"] == (
        "GENE_SPECIFIC_MAPPING_REQUIRED"
    ):

        return (
            "The available ChEMBL mapping resolved only to a "
            "non-gene-specific protein complex; direct drug "
            "attribution was therefore not made."
        )

    return (
        "Insufficient pharmacological evidence was identified "
        "for repurposing prioritization."
    )


df["scientific_interpretation"] = df.apply(
    interpretation,
    axis=1
)


# ------------------------------------------------------------
# 9. Rank repurposing candidates
# ------------------------------------------------------------

df = df.sort_values(
    [
        "repurposing_status",
        "project3_drug_repurposing_score",
        "drug_count",
    ],
    ascending=[True, False, False]
).reset_index(drop=True)


# Candidate rank only for actual repurposing candidates

candidate_mask = (
    df["repurposing_status"]
    == "REPURPOSING_CANDIDATE"
)

df["project3_repurposing_rank"] = pd.NA

candidate_count = int(candidate_mask.sum())

if candidate_count > 0:

    ranks = range(1, candidate_count + 1)

    df.loc[
        candidate_mask,
        "project3_repurposing_rank"
    ] = list(ranks)


# ------------------------------------------------------------
# 10. Save full evidence assessment
# ------------------------------------------------------------

assessment_output = (
    OUTDIR
    / "project3_drug_evidence_assessment.csv"
)

df.to_csv(
    assessment_output,
    index=False
)

print("\nDrug evidence assessment saved:")
print(assessment_output)


# ------------------------------------------------------------
# 11. Create repurposing shortlist
# ------------------------------------------------------------

shortlist = df[
    df["repurposing_status"]
    == "REPURPOSING_CANDIDATE"
].copy()

shortlist = shortlist.sort_values(
    "project3_drug_repurposing_score",
    ascending=False
)


shortlist_output = (
    OUTDIR
    / "project3_repurposing_candidates.csv"
)

shortlist.to_csv(
    shortlist_output,
    index=False
)

print("\nRepurposing candidate shortlist saved:")
print(shortlist_output)


# ------------------------------------------------------------
# 12. Print candidate results
# ------------------------------------------------------------

print("\n" + "=" * 70)
print("DRUG REPURPOSING CANDIDATES")
print("=" * 70)

if len(shortlist) == 0:

    print(
        "\nNo direct repurposing candidates were identified "
        "from the current corrected ChEMBL dataset."
    )

else:

    display_columns = [
        "gene_symbol",
        "drug_count",
        "pharmacological_evidence_score",
        "project3_drug_repurposing_score",
        "repurposing_status",
    ]

    print(
        shortlist[display_columns].to_string(
            index=False
        )
    )


# ------------------------------------------------------------
# 13. Create visualization
# ------------------------------------------------------------

plot_df = df[
    df["drug_count"] > 0
].copy()

plot_df = plot_df.sort_values(
    "project3_drug_repurposing_score",
    ascending=True
)


figure_output = (
    OUTDIR
    / "project3_drug_evidence.png"
)


plt.figure(
    figsize=(10, 6)
)

if len(plot_df) > 0:

    plt.barh(
        plot_df["gene_symbol"],
        plot_df["project3_drug_repurposing_score"]
    )

    plt.xlabel(
        "Drug repurposing evidence score"
    )

    plt.ylabel(
        "Target"
    )

    plt.title(
        "Project 3 — Pharmacological evidence for prioritized targets"
    )

else:

    plt.text(
        0.5,
        0.5,
        "No direct drug associations identified",
        ha="center",
        va="center",
        fontsize=14
    )

    plt.axis("off")


plt.tight_layout()

plt.savefig(
    figure_output,
    dpi=300,
    bbox_inches="tight"
)

plt.close()

print("\nFigure saved:")
print(figure_output)


# ------------------------------------------------------------
# 14. Summary statistics
# ------------------------------------------------------------

total_targets = len(df)

direct_targets = int(
    df["direct_pharmacological_evidence"].sum()
)

no_drug_targets = int(
    (
        df["repurposing_status"]
        == "NO_CURRENT_DRUG_ASSOCIATION_IDENTIFIED"
    ).sum()
)

gene_specific_mapping_required = int(
    (
        df["repurposing_status"]
        == "GENE_SPECIFIC_MAPPING_REQUIRED"
    ).sum()
)


# ------------------------------------------------------------
# 15. Generate summary report
# ------------------------------------------------------------

summary_output = (
    OUTDIR
    / "project3_drug_evidence_summary.txt"
)

with open(
    summary_output,
    "w",
    encoding="utf-8"
) as f:

    f.write(
        "PROJECT 3 — DRUG REPURPOSING AND "
        "PHARMACOLOGICAL EVIDENCE ASSESSMENT\n"
    )

    f.write("=" * 75 + "\n\n")

    f.write("INPUT\n")
    f.write("-" * 75 + "\n")

    f.write(
        "Corrected ChEMBL target/drug interaction results "
        "from Project 3 Script 03B were used.\n\n"
    )

    f.write("SUMMARY\n")
    f.write("-" * 75 + "\n")

    f.write(
        f"Total prioritized targets: {total_targets}\n"
    )

    f.write(
        f"Targets with direct pharmacological evidence: "
        f"{direct_targets}\n"
    )

    f.write(
        f"Targets without identified drug mechanisms: "
        f"{no_drug_targets}\n"
    )

    f.write(
        f"Targets requiring gene-specific mapping: "
        f"{gene_specific_mapping_required}\n"
    )

    f.write(
        f"Repurposing candidates identified: "
        f"{candidate_count}\n\n"
    )

    f.write("IMPORTANT SCIENTIFIC INTERPRETATION\n")
    f.write("-" * 75 + "\n")

    f.write(
        "The identification of an existing pharmacological "
        "association does not demonstrate efficacy against "
        "oral squamous cell carcinoma. Candidates are therefore "
        "reported as computationally prioritized repurposing "
        "opportunities requiring further experimental or clinical "
        "evaluation.\n\n"
    )

    f.write("REPURPOSING CANDIDATES\n")
    f.write("-" * 75 + "\n")

    if len(shortlist) == 0:

        f.write(
            "No direct repurposing candidates were identified.\n"
        )

    else:

        for _, row in shortlist.iterrows():

            f.write(
                f"{row['gene_symbol']} | "
                f"drug_count={int(row['drug_count'])} | "
                f"score="
                f"{row['project3_drug_repurposing_score']:.3f}\n"
            )

    f.write("\nTARGETS WITHOUT DIRECT DRUG EVIDENCE\n")
    f.write("-" * 75 + "\n")

    no_drug = df[
        df["drug_count"] == 0
    ]

    for _, row in no_drug.iterrows():

        f.write(
            f"{row['gene_symbol']} | "
            f"{row['repurposing_status']}\n"
        )

    f.write("\nOUTPUT FILES\n")
    f.write("-" * 75 + "\n")

    f.write(
        f"{assessment_output}\n"
    )

    f.write(
        f"{shortlist_output}\n"
    )

    f.write(
        f"{figure_output}\n"
    )

    f.write(
        f"{summary_output}\n"
    )


print("\nSummary saved:")
print(summary_output)


print("\n" + "=" * 70)
print("PROJECT 3 — SCRIPT 04 COMPLETE")
print("=" * 70)