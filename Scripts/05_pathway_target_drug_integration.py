from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt


# ============================================================
# PROJECT 3 — SCRIPT 05
# Pathway–Target–Drug Integration
# ============================================================

PROJECT = Path(__file__).resolve().parents[1]

# ------------------------------------------------------------
# Inputs
# ------------------------------------------------------------

ENRICHMENT = (
    PROJECT
    / "Results"
    / ".."
    / "Data"
    / "Project2_Input"
    / "functional_enrichment_results.csv"
)

# Fallback: Project 2 result directly
ENRICHMENT_ALT = (
    PROJECT.parent
    / "Project 2"
    / "Results"
    / "Functional_Enrichment"
    / "functional_enrichment_results.csv"
)

TARGETS = (
    PROJECT
    / "Results"
    / "Therapeutic_Target_Assessment"
    / "project3_priority_targets.csv"
)

DRUGS = (
    PROJECT
    / "Results"
    / "Drug_Repurposing"
    / "project3_drug_evidence_assessment.csv"
)

OUTDIR = (
    PROJECT
    / "Results"
    / "Pathway_Target_Drug_Integration"
)

OUTDIR.mkdir(
    parents=True,
    exist_ok=True
)


print("=" * 70)
print("PROJECT 3 — SCRIPT 05")
print("Pathway–Target–Drug Integration")
print("=" * 70)


# ------------------------------------------------------------
# 1. Locate enrichment file
# ------------------------------------------------------------

if ENRICHMENT.exists():
    enrichment_file = ENRICHMENT

elif ENRICHMENT_ALT.exists():
    enrichment_file = ENRICHMENT_ALT

else:
    raise FileNotFoundError(
        "Could not find functional enrichment results.\n"
        f"Checked:\n{ENRICHMENT}\n{ENRICHMENT_ALT}"
    )


# ------------------------------------------------------------
# 2. Check remaining inputs
# ------------------------------------------------------------

for name, file in {
    "Priority targets": TARGETS,
    "Drug evidence": DRUGS,
}.items():

    if not file.exists():

        raise FileNotFoundError(
            f"Missing {name} input:\n{file}"
        )


print("\nInput files found:")
print(f"Enrichment: {enrichment_file}")
print(f"Targets:    {TARGETS}")
print(f"Drug data:  {DRUGS}")


# ------------------------------------------------------------
# 3. Load data
# ------------------------------------------------------------

enrichment = pd.read_csv(
    enrichment_file
)

targets = pd.read_csv(
    TARGETS
)

drugs = pd.read_csv(
    DRUGS
)

print("\nInput summary:")
print(f"Enrichment records: {len(enrichment)}")
print(f"Priority targets:   {len(targets)}")
print(f"Drug records:       {len(drugs)}")


# ------------------------------------------------------------
# 4. Validate target column
# ------------------------------------------------------------

if "gene_symbol" not in targets.columns:

    raise ValueError(
        "Priority target file does not contain "
        "'gene_symbol'."
    )

targets["gene_symbol"] = (
    targets["gene_symbol"]
    .astype(str)
    .str.upper()
    .str.strip()
)


# ------------------------------------------------------------
# 5. Validate drug evidence
# ------------------------------------------------------------

if "gene_symbol" not in drugs.columns:

    raise ValueError(
        "Drug evidence file does not contain "
        "'gene_symbol'."
    )

drugs["gene_symbol"] = (
    drugs["gene_symbol"]
    .astype(str)
    .str.upper()
    .str.strip()
)


# ------------------------------------------------------------
# 6. Identify enrichment columns
# ------------------------------------------------------------

print("\nEnrichment columns:")
print(list(enrichment.columns))


def find_column(
    dataframe,
    candidates
):

    lower_map = {
        str(c).lower(): c
        for c in dataframe.columns
    }

    for candidate in candidates:

        if candidate.lower() in lower_map:

            return lower_map[
                candidate.lower()
            ]

    return None


term_column = find_column(
    enrichment,
    [
        "term_name",
        "term",
        "pathway",
        "pathway_name",
        "description",
        "name",
    ]
)

gene_column = find_column(
    enrichment,
    [
        "gene_symbol",
        "gene",
        "genes",
        "gene_symbols",
        "leading_genes",
        "core_enrichment",
    ]
)

pvalue_column = find_column(
    enrichment,
    [
        "p_value",
        "pvalue",
        "p-value",
        "p",
    ]
)

fdr_column = find_column(
    enrichment,
    [
        "FDR",
        "fdr",
        "adjusted_p_value",
        "padj",
        "q_value",
    ]
)


if term_column is None:

    raise ValueError(
        "Could not identify the pathway/term column "
        "in the enrichment results."
    )


print("\nDetected enrichment columns:")
print(f"Pathway column: {term_column}")
print(f"Gene column:    {gene_column}")
print(f"P-value column: {pvalue_column}")
print(f"FDR column:     {fdr_column}")


# ------------------------------------------------------------
# 7. Prepare enrichment table
# ------------------------------------------------------------

enrichment = enrichment.copy()

enrichment["pathway_name"] = (
    enrichment[term_column]
    .astype(str)
    .str.strip()
)


if pvalue_column is not None:

    enrichment["pathway_p_value"] = pd.to_numeric(
        enrichment[pvalue_column],
        errors="coerce"
    )

else:

    enrichment["pathway_p_value"] = pd.NA


if fdr_column is not None:

    enrichment["pathway_FDR"] = pd.to_numeric(
        enrichment[fdr_column],
        errors="coerce"
    )

else:

    enrichment["pathway_FDR"] = pd.NA


# ------------------------------------------------------------
# 8. Normalize gene-level enrichment information
# ------------------------------------------------------------

if gene_column is not None:

    enrichment["enrichment_gene_text"] = (
        enrichment[gene_column]
        .fillna("")
        .astype(str)
        .str.upper()
    )

else:

    enrichment["enrichment_gene_text"] = ""


# ------------------------------------------------------------
# 9. Match targets to pathways
# ------------------------------------------------------------

target_pathway_records = []


for _, target_row in targets.iterrows():

    gene = target_row["gene_symbol"]

    matched = False

    for _, pathway_row in enrichment.iterrows():

        gene_text = pathway_row[
            "enrichment_gene_text"
        ]

        if not gene_text:

            continue

        # Normalize common delimiters
        normalized = (
            gene_text
            .replace(";", ",")
            .replace("|", ",")
            .replace("/", ",")
            .replace(" ", ",")
        )

        genes_in_term = {
            x.strip()
            for x in normalized.split(",")
            if x.strip()
        }

        if gene in genes_in_term:

            matched = True

            record = target_row.to_dict()

            record.update({
                "pathway_name":
                    pathway_row["pathway_name"],

                "pathway_p_value":
                    pathway_row["pathway_p_value"],

                "pathway_FDR":
                    pathway_row["pathway_FDR"],

                "pathway_evidence":
                    "GENE_LEVEL_ENRICHMENT_MATCH",

                "pathway_evidence_confidence":
                    "HIGH",
            })

            target_pathway_records.append(
                record
            )


    # No gene-level pathway match
    if not matched:

        record = target_row.to_dict()

        record.update({
            "pathway_name": pd.NA,
            "pathway_p_value": pd.NA,
            "pathway_FDR": pd.NA,
            "pathway_evidence":
                "NO_GENE_LEVEL_PATHWAY_MATCH",
            "pathway_evidence_confidence":
                "NOT_ESTABLISHED",
        })

        target_pathway_records.append(
            record
        )


pathway_targets = pd.DataFrame(
    target_pathway_records
)


# ------------------------------------------------------------
# 10. Merge drug evidence
# ------------------------------------------------------------

drug_columns = [
    "gene_symbol",
    "drug_count",
    "pharmacological_evidence_score",
    "project3_drug_repurposing_score",
    "repurposing_status",
    "therapeutic_evidence_class",
]


available_drug_columns = [
    col
    for col in drug_columns
    if col in drugs.columns
]


drug_subset = drugs[
    available_drug_columns
].copy()


pathway_target_drug = pathway_targets.merge(
    drug_subset,
    on="gene_symbol",
    how="left",
    suffixes=("", "_drug")
)


# ------------------------------------------------------------
# 11. Define pathway–drug integration class
# ------------------------------------------------------------

def integration_class(row):

    pathway = (
        row["pathway_evidence"]
        == "GENE_LEVEL_ENRICHMENT_MATCH"
    )

    drug = (
        pd.notna(
            row.get("drug_count", pd.NA)
        )
        and float(
            row.get("drug_count", 0)
        ) > 0
    )

    if pathway and drug:

        return "PATHWAY_TARGET_DRUG_SUPPORTED"

    if pathway and not drug:

        return "PATHWAY_SUPPORTED_TARGET_NO_DRUG"

    if not pathway and drug:

        return "DRUG_SUPPORTED_TARGET_NO_GENE_PATHWAY_MATCH"

    return "TARGET_WITHOUT_DIRECT_PATHWAY_OR_DRUG_LINK"


pathway_target_drug[
    "integration_class"
] = pathway_target_drug.apply(
    integration_class,
    axis=1
)


# ------------------------------------------------------------
# 12. Conservative integrated score
# ------------------------------------------------------------

def numeric_value(
    row,
    column
):

    if column not in row.index:

        return 0.0

    value = pd.to_numeric(
        row[column],
        errors="coerce"
    )

    if pd.isna(value):

        return 0.0

    return float(value)


pathway_target_drug[
    "pathway_evidence_score"
] = (
    pathway_target_drug[
        "pathway_evidence_confidence"
    ]
    .map({
        "HIGH": 1.0,
        "MEDIUM": 0.6,
        "LOW": 0.3,
        "NOT_ESTABLISHED": 0.0,
    })
    .fillna(0.0)
)


pathway_target_drug[
    "integrated_project3_score"
] = (
    0.40
    * pathway_target_drug.apply(
        lambda x: numeric_value(
            x,
            "target_evidence_score"
        ),
        axis=1
    )
    +
    0.25
    * pathway_target_drug[
        "pathway_evidence_score"
    ]
    +
    0.35
    * pathway_target_drug.apply(
        lambda x: numeric_value(
            x,
            "project3_drug_repurposing_score"
        ),
        axis=1
    )
)


# ------------------------------------------------------------
# 13. Rank integrated candidates
# ------------------------------------------------------------

pathway_target_drug = (
    pathway_target_drug
    .sort_values(
        "integrated_project3_score",
        ascending=False
    )
    .reset_index(drop=True)
)

pathway_target_drug[
    "project3_integrated_rank"
] = (
    pathway_target_drug.index + 1
)


# ------------------------------------------------------------
# 14. Save complete integration table
# ------------------------------------------------------------

integration_output = (
    OUTDIR
    / "project3_pathway_target_drug_integration.csv"
)

pathway_target_drug.to_csv(
    integration_output,
    index=False
)

print("\nIntegrated pathway-target-drug table saved:")
print(integration_output)


# ------------------------------------------------------------
# 15. Create high-confidence integrated shortlist
# ------------------------------------------------------------

shortlist = pathway_target_drug[
    (
        pathway_target_drug[
            "integration_class"
        ]
        == "PATHWAY_TARGET_DRUG_SUPPORTED"
    )
].copy()


shortlist = shortlist.sort_values(
    "integrated_project3_score",
    ascending=False
)


shortlist_output = (
    OUTDIR
    / "project3_pathway_target_drug_shortlist.csv"
)

shortlist.to_csv(
    shortlist_output,
    index=False
)

print("\nIntegrated shortlist saved:")
print(shortlist_output)


# ------------------------------------------------------------
# 16. Print results
# ------------------------------------------------------------

print("\n" + "=" * 70)
print("PATHWAY–TARGET–DRUG INTEGRATION RESULTS")
print("=" * 70)

print(
    f"\nTargets with gene-level pathway matches: "
    f"{pathway_target_drug['pathway_evidence'].eq('GENE_LEVEL_ENRICHMENT_MATCH').sum()}"
)

print(
    f"Targets with direct drug evidence: "
    f"{pathway_target_drug['drug_count'].gt(0).sum()}"
)

print(
    f"Targets with both pathway and drug evidence: "
    f"{len(shortlist)}"
)


display_columns = [
    "project3_integrated_rank",
    "gene_symbol",
    "pathway_name",
    "drug_count",
    "integration_class",
    "integrated_project3_score",
]


available_display = [
    col
    for col in display_columns
    if col in pathway_target_drug.columns
]


print(
    pathway_target_drug[
        available_display
    ].head(15).to_string(
        index=False
    )
)


# ------------------------------------------------------------
# 17. Visualization
# ------------------------------------------------------------

plot_df = pathway_target_drug.copy()

plot_df = plot_df.sort_values(
    "integrated_project3_score",
    ascending=True
)


figure_output = (
    OUTDIR
    / "project3_pathway_target_drug_integration.png"
)


plt.figure(
    figsize=(11, 7)
)

plt.barh(
    plot_df["gene_symbol"],
    plot_df["integrated_project3_score"]
)

plt.xlabel(
    "Integrated Project 3 evidence score"
)

plt.ylabel(
    "Therapeutic target"
)

plt.title(
    "Project 3 — Pathway–Target–Drug Integration"
)

plt.grid(
    axis="x",
    alpha=0.25
)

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
# 18. Summary report
# ------------------------------------------------------------

summary_output = (
    OUTDIR
    / "project3_pathway_target_drug_summary.txt"
)


pathway_matches = int(
    pathway_target_drug[
        "pathway_evidence"
    ].eq(
        "GENE_LEVEL_ENRICHMENT_MATCH"
    ).sum()
)

drug_matches = int(
    pathway_target_drug[
        "drug_count"
    ].gt(0).sum()
)

combined_matches = int(
    len(shortlist)
)


with open(
    summary_output,
    "w",
    encoding="utf-8"
) as f:

    f.write(
        "PROJECT 3 — PATHWAY–TARGET–DRUG INTEGRATION\n"
    )

    f.write("=" * 75 + "\n\n")

    f.write("PURPOSE\n")
    f.write("-" * 75 + "\n")

    f.write(
        "This analysis integrates validated Project 2 biomarkers, "
        "Project 3 therapeutic target prioritization, Project 2 "
        "functional enrichment, and corrected ChEMBL pharmacological "
        "evidence.\n\n"
    )

    f.write(
        "Pathway relationships are reported only when a target gene "
        "could be matched to gene-level enrichment information. "
        "No pathway relationship was inferred solely from the "
        "biological plausibility of a target.\n\n"
    )

    f.write("RESULTS\n")
    f.write("-" * 75 + "\n")

    f.write(
        f"Priority targets analyzed: "
        f"{len(targets)}\n"
    )

    f.write(
        f"Targets with gene-level pathway matches: "
        f"{pathway_matches}\n"
    )

    f.write(
        f"Targets with direct drug evidence: "
        f"{drug_matches}\n"
    )

    f.write(
        f"Targets with both pathway and drug evidence: "
        f"{combined_matches}\n\n"
    )

    f.write("INTEGRATED CANDIDATES\n")
    f.write("-" * 75 + "\n")

    if len(shortlist) == 0:

        f.write(
            "No target had both direct gene-level pathway "
            "and direct drug evidence in the available datasets.\n"
        )

    else:

        for _, row in shortlist.iterrows():

            f.write(
                f"{row['gene_symbol']} | "
                f"pathway={row['pathway_name']} | "
                f"drug_count={int(row['drug_count'])} | "
                f"score="
                f"{row['integrated_project3_score']:.3f}\n"
            )

    f.write("\nSCIENTIFIC LIMITATION\n")
    f.write("-" * 75 + "\n")

    f.write(
        "Drug-target association does not establish therapeutic "
        "efficacy in OSCC. Similarly, pathway enrichment does not "
        "demonstrate that modulation of a pathway will produce a "
        "therapeutic response. The integrated results therefore "
        "represent computational prioritization for subsequent "
        "investigation.\n\n"
    )

    f.write("OUTPUT FILES\n")
    f.write("-" * 75 + "\n")

    f.write(
        f"{integration_output}\n"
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
print("PROJECT 3 — SCRIPT 05 COMPLETE")
print("=" * 70)