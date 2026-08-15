from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt


# ============================================================
# PROJECT 3 — SCRIPT 05B
# Corrected Pathway–Target–Drug Integration
#
# Integrates:
#   1. Project 3 target priority
#   2. Project 2 pathway evidence
#   3. Project 3 drug/pharmacological evidence
#
# IMPORTANT:
# This script does NOT claim that any drug is effective against
# OSCC. It identifies computationally prioritized candidates.
# ============================================================


PROJECT = Path(__file__).resolve().parents[1]


# ------------------------------------------------------------
# INPUTS
# ------------------------------------------------------------

TARGETS = (
    PROJECT
    / "Results"
    / "Therapeutic_Target_Assessment"
    / "project3_priority_targets.csv"
)

PATHWAY_ANNOTATIONS = (
    PROJECT
    / "Results"
    / "Pathway_Target_Drug_Integration"
    / "project3_target_pathway_annotations.csv"
)

PATHWAY_MATCHES = (
    PROJECT
    / "Results"
    / "Pathway_Target_Drug_Integration"
    / "project3_target_pathway_matches.csv"
)

DRUG_EVIDENCE = (
    PROJECT
    / "Results"
    / "Drug_Repurposing"
    / "project3_drug_evidence_assessment.csv"
)

DRUG_SUMMARY = (
    PROJECT
    / "Results"
    / "Gene_Drug_Interactions"
    / "project3_corrected_target_drug_summary.csv"
)


# ------------------------------------------------------------
# OUTPUT DIRECTORY
# ------------------------------------------------------------

OUTDIR = (
    PROJECT
    / "Results"
    / "Pathway_Target_Drug_Integration"
)

OUTDIR.mkdir(
    parents=True,
    exist_ok=True
)


INTEGRATION_OUTPUT = (
    OUTDIR
    / "project3_pathway_target_drug_integration_v2.csv"
)

SHORTLIST_OUTPUT = (
    OUTDIR
    / "project3_pathway_target_drug_shortlist_v2.csv"
)

PATHWAY_SUMMARY_OUTPUT = (
    OUTDIR
    / "project3_target_pathway_summary.csv"
)

FIGURE_OUTPUT = (
    OUTDIR
    / "project3_pathway_target_drug_integration_v2.png"
)

REPORT_OUTPUT = (
    OUTDIR
    / "project3_pathway_target_drug_summary_v2.txt"
)


print("=" * 70)
print("PROJECT 3 — SCRIPT 05B")
print("Corrected Pathway–Target–Drug Integration")
print("=" * 70)


# ------------------------------------------------------------
# 1. Check inputs
# ------------------------------------------------------------

inputs = {
    "Priority targets": TARGETS,
    "Pathway annotations": PATHWAY_ANNOTATIONS,
    "Pathway matches": PATHWAY_MATCHES,
    "Drug evidence": DRUG_EVIDENCE,
    "Drug summary": DRUG_SUMMARY,
}


for name, file in inputs.items():

    if not file.exists():

        raise FileNotFoundError(
            f"Missing {name} input:\n{file}"
        )


print("\nAll required input files found.")


# ------------------------------------------------------------
# 2. Load data
# ------------------------------------------------------------

targets = pd.read_csv(TARGETS)
annotations = pd.read_csv(PATHWAY_ANNOTATIONS)
matches = pd.read_csv(PATHWAY_MATCHES)
drug_evidence = pd.read_csv(DRUG_EVIDENCE)
drug_summary = pd.read_csv(DRUG_SUMMARY)


print("\nInput summary:")
print(f"Priority targets: {len(targets)}")
print(f"Pathway annotations: {len(annotations)}")
print(f"Pathway matches: {len(matches)}")
print(f"Drug evidence records: {len(drug_evidence)}")
print(f"Drug summary records: {len(drug_summary)}")


# ------------------------------------------------------------
# 3. Validate target column
# ------------------------------------------------------------

if "gene_symbol" not in targets.columns:

    raise ValueError(
        "Priority target file does not contain gene_symbol."
    )


targets["gene_symbol"] = (
    targets["gene_symbol"]
    .astype(str)
    .str.upper()
    .str.strip()
)


# ------------------------------------------------------------
# 4. Normalize pathway match data
# ------------------------------------------------------------

if not matches.empty:

    matches["gene_symbol"] = (
        matches["gene_symbol"]
        .astype(str)
        .str.upper()
        .str.strip()
    )


# ------------------------------------------------------------
# 5. Build target-level pathway summary
# ------------------------------------------------------------

pathway_summary_rows = []


for gene in targets["gene_symbol"].unique():

    gene_matches = matches[
        matches["gene_symbol"] == gene
    ]


    if gene_matches.empty:

        pathway_count = 0
        source_count = 0
        best_p = None

        pathway_names = []

    else:

        pathway_count = (
            gene_matches[
                "project2_pathway_name"
            ]
            .dropna()
            .astype(str)
            .nunique()
        )


        source_count = (
            gene_matches[
                "project2_pathway_source"
            ]
            .dropna()
            .astype(str)
            .nunique()
        )


        if "project2_p_value" in gene_matches.columns:

            pvalues = pd.to_numeric(
                gene_matches["project2_p_value"],
                errors="coerce"
            ).dropna()

            if len(pvalues) > 0:

                best_p = float(
                    pvalues.min()
                )

            else:

                best_p = None

        else:

            best_p = None


        pathway_names = (
            gene_matches[
                "project2_pathway_name"
            ]
            .dropna()
            .astype(str)
            .drop_duplicates()
            .tolist()
        )


    pathway_summary_rows.append({

        "gene_symbol": gene,

        "project3_pathway_count":
            pathway_count,

        "project3_pathway_source_count":
            source_count,

        "project3_best_pathway_p_value":
            best_p,

        "project3_pathway_names":
            "; ".join(pathway_names[:20]),

    })


pathway_summary = pd.DataFrame(
    pathway_summary_rows
)


# ------------------------------------------------------------
# 6. Save pathway summary
# ------------------------------------------------------------

pathway_summary.to_csv(
    PATHWAY_SUMMARY_OUTPUT,
    index=False
)


# ------------------------------------------------------------
# 7. Prepare drug evidence
# ------------------------------------------------------------

if "gene_symbol" not in drug_evidence.columns:

    raise ValueError(
        "Drug evidence file does not contain gene_symbol."
    )


drug_evidence["gene_symbol"] = (
    drug_evidence["gene_symbol"]
    .astype(str)
    .str.upper()
    .str.strip()
)


# ------------------------------------------------------------
# 8. Identify useful drug columns
# ------------------------------------------------------------

print("\nDrug evidence columns:")
print(
    drug_evidence.columns.tolist()
)


# ------------------------------------------------------------
# 9. Merge target + pathway + drug evidence
# ------------------------------------------------------------

integrated = targets.copy()


# ---- pathway evidence ----

integrated = integrated.merge(
    pathway_summary,
    on="gene_symbol",
    how="left"
)


# ---- drug evidence ----

drug_merge_columns = [
    col
    for col in [
        "gene_symbol",
        "drug_count",
        "pharmacological_evidence_score",
        "project3_drug_repurposing_score",
        "repurposing_status"
    ]
    if col in drug_evidence.columns
]


drug_merge = (
    drug_evidence[
        drug_merge_columns
    ]
    .drop_duplicates(
        subset=["gene_symbol"]
    )
)


integrated = integrated.merge(
    drug_merge,
    on="gene_symbol",
    how="left"
)


# ------------------------------------------------------------
# 10. Fill missing values
# ------------------------------------------------------------

integrated[
    "project3_pathway_count"
] = pd.to_numeric(
    integrated[
        "project3_pathway_count"
    ],
    errors="coerce"
).fillna(0)


integrated[
    "project3_pathway_source_count"
] = pd.to_numeric(
    integrated[
        "project3_pathway_source_count"
    ],
    errors="coerce"
).fillna(0)


integrated[
    "pharmacological_evidence_score"
] = pd.to_numeric(
    integrated[
        "pharmacological_evidence_score"
    ],
    errors="coerce"
).fillna(0)


integrated[
    "project3_drug_repurposing_score"
] = pd.to_numeric(
    integrated[
        "project3_drug_repurposing_score"
    ],
    errors="coerce"
).fillna(0)


integrated[
    "drug_count"
] = pd.to_numeric(
    integrated[
        "drug_count"
    ],
    errors="coerce"
).fillna(0)


# ------------------------------------------------------------
# 11. Calculate pathway evidence score
# ------------------------------------------------------------

# We use a conservative capped pathway score.
#
# 0 pathways = 0
# 1 pathway = 0.40
# 2 pathways = 0.55
# 3 pathways = 0.65
# 4 pathways = 0.72
# 5 pathways = 0.78
# 10+ pathways approaches 1.0
#
# This prevents pathway count alone from dominating the
# therapeutic evidence score.

integrated[
    "pathway_evidence_score"
] = (
    1
    -
    1
    /
    (
        1
        +
        integrated[
            "project3_pathway_count"
        ]
        / 2
    )
)


# ------------------------------------------------------------
# 12. Strong pathway evidence flag
# ------------------------------------------------------------

integrated[
    "pathway_supported"
] = (
    integrated[
        "project3_pathway_count"
    ]
    > 0
)


# ------------------------------------------------------------
# 13. Drug evidence flag
# ------------------------------------------------------------

integrated[
    "drug_supported"
] = (
    integrated[
        "drug_count"
    ]
    > 0
)


# ------------------------------------------------------------
# 14. Repurposing flag
# ------------------------------------------------------------

if "repurposing_status" in integrated.columns:

    integrated[
        "repurposing_candidate"
    ] = (
        integrated[
            "repurposing_status"
        ]
        .astype(str)
        .str.upper()
        .eq(
            "REPURPOSING_CANDIDATE"
        )
    )

else:

    integrated[
        "repurposing_candidate"
    ] = False


# ------------------------------------------------------------
# 15. Target evidence score
# ------------------------------------------------------------

if "target_evidence_score" in integrated.columns:

    integrated[
        "target_evidence_score"
    ] = pd.to_numeric(
        integrated[
            "target_evidence_score"
        ],
        errors="coerce"
    ).fillna(0)

else:

    integrated[
        "target_evidence_score"
    ] = 0


# ------------------------------------------------------------
# 16. Calculate integrated Project 3 score
# ------------------------------------------------------------

# Evidence weights:
#
# 40% target evidence
# 25% pathway evidence
# 35% pharmacological evidence
#
# This keeps the Project 2 validation/network evidence
# dominant while still allowing pharmacological evidence
# to substantially influence translational prioritization.

integrated[
    "integrated_project3_score"
] = (
    0.40
    * integrated[
        "target_evidence_score"
    ]
    +
    0.25
    * integrated[
        "pathway_evidence_score"
    ]
    +
    0.35
    * integrated[
        "pharmacological_evidence_score"
    ]
)


# ------------------------------------------------------------
# 17. Integration classification
# ------------------------------------------------------------

def classify(row):

    target = (
        row[
            "target_evidence_score"
        ]
        > 0
    )

    pathway = bool(
        row[
            "pathway_supported"
        ]
    )

    drug = bool(
        row[
            "drug_supported"
        ]
    )

    repurpose = bool(
        row[
            "repurposing_candidate"
        ]
    )


    if target and pathway and drug:

        if repurpose:

            return (
                "TARGET_PATHWAY_DRUG_REPURPOSING"
            )

        return (
            "TARGET_PATHWAY_DRUG_SUPPORTED"
        )


    if target and pathway:

        return (
            "TARGET_PATHWAY_SUPPORTED"
        )


    if target and drug:

        return (
            "TARGET_DRUG_SUPPORTED"
        )


    if target:

        return (
            "TARGET_SUPPORTED_ONLY"
        )


    return (
        "LIMITED_INTEGRATED_EVIDENCE"
    )


integrated[
    "integration_class"
] = integrated.apply(
    classify,
    axis=1
)


# ------------------------------------------------------------
# 18. Therapeutic interpretation class
# ------------------------------------------------------------

def therapeutic_class(row):

    if (
        row["repurposing_candidate"]
        and
        row["pathway_supported"]
    ):

        return "HIGH_PRIORITY_REPURPOSING_CANDIDATE"


    if (
        row["drug_supported"]
        and
        row["pathway_supported"]
    ):

        return "DRUG_AND_PATHWAY_SUPPORTED_TARGET"


    if row["drug_supported"]:

        return "DRUG_SUPPORTED_TARGET"


    if row["pathway_supported"]:

        return "PATHWAY_SUPPORTED_TARGET"


    return "TARGET_PRIORITY_WITHOUT_ADDITIONAL_SUPPORT"


integrated[
    "therapeutic_interpretation"
] = integrated.apply(
    therapeutic_class,
    axis=1
)


# ------------------------------------------------------------
# 19. Rank targets
# ------------------------------------------------------------

integrated = integrated.sort_values(
    "integrated_project3_score",
    ascending=False
).reset_index(
    drop=True
)


integrated[
    "project3_integrated_rank"
] = (
    integrated.index
    + 1
)


# ------------------------------------------------------------
# 20. Reorder important columns
# ------------------------------------------------------------

preferred_columns = [

    "project3_integrated_rank",
    "gene_symbol",

    "validation_strength",

    "ppi_hub",
    "network_rank",

    "target_evidence_score",

    "project3_pathway_count",
    "project3_pathway_source_count",
    "project3_best_pathway_p_value",

    "pathway_evidence_score",
    "pathway_supported",

    "drug_count",
    "pharmacological_evidence_score",
    "drug_supported",

    "project3_drug_repurposing_score",
    "repurposing_candidate",

    "integration_class",
    "therapeutic_interpretation",

    "integrated_project3_score",

    "project3_pathway_names"
]


existing_preferred = [
    col
    for col in preferred_columns
    if col in integrated.columns
]


remaining = [
    col
    for col in integrated.columns
    if col not in existing_preferred
]


integrated = integrated[
    existing_preferred + remaining
]


# ------------------------------------------------------------
# 21. Save integrated table
# ------------------------------------------------------------

integrated.to_csv(
    INTEGRATION_OUTPUT,
    index=False
)


# ------------------------------------------------------------
# 22. Create final shortlist
# ------------------------------------------------------------

shortlist = integrated.head(10).copy()


shortlist.to_csv(
    SHORTLIST_OUTPUT,
    index=False
)


# ------------------------------------------------------------
# 23. Summary statistics
# ------------------------------------------------------------

total_targets = len(integrated)

pathway_supported_count = int(
    integrated[
        "pathway_supported"
    ].sum()
)

drug_supported_count = int(
    integrated[
        "drug_supported"
    ].sum()
)

both_count = int(
    (
        integrated[
            "pathway_supported"
        ]
        &
        integrated[
            "drug_supported"
        ]
    ).sum()
)

repurposing_count = int(
    integrated[
        "repurposing_candidate"
    ].sum()
)


# ------------------------------------------------------------
# 24. Print results
# ------------------------------------------------------------

print("\n" + "=" * 70)
print("CORRECTED PATHWAY–TARGET–DRUG INTEGRATION")
print("=" * 70)

print(
    f"\nTargets analyzed: {total_targets}"
)

print(
    f"Targets with pathway evidence: "
    f"{pathway_supported_count}"
)

print(
    f"Targets with direct drug evidence: "
    f"{drug_supported_count}"
)

print(
    f"Targets with both pathway + drug evidence: "
    f"{both_count}"
)

print(
    f"Repurposing candidates: "
    f"{repurposing_count}"
)


print("\nTop integrated targets:")

display_columns = [

    "project3_integrated_rank",
    "gene_symbol",
    "project3_pathway_count",
    "drug_count",
    "pharmacological_evidence_score",
    "integrated_project3_score",
    "integration_class"
]


print(
    integrated[
        display_columns
    ].to_string(
        index=False
    )
)


# ------------------------------------------------------------
# 25. Create figure
# ------------------------------------------------------------

plot_data = integrated.head(10).copy()

plot_data = plot_data.sort_values(
    "integrated_project3_score"
)


fig, ax = plt.subplots(
    figsize=(12, 8)
)


ax.barh(
    plot_data["gene_symbol"],
    plot_data[
        "integrated_project3_score"
    ]
)


ax.set_xlabel(
    "Integrated Project 3 score"
)

ax.set_ylabel(
    "Target"
)

ax.set_title(
    "Project 3 — Pathway–Target–Drug Prioritization"
)

ax.grid(
    axis="x",
    alpha=0.25
)


plt.tight_layout()


plt.savefig(
    FIGURE_OUTPUT,
    dpi=300,
    bbox_inches="tight"
)


plt.close()


# ------------------------------------------------------------
# 26. Generate report
# ------------------------------------------------------------

with open(
    REPORT_OUTPUT,
    "w",
    encoding="utf-8"
) as f:

    f.write(
        "PROJECT 3 — PATHWAY–TARGET–DRUG INTEGRATION\n"
    )

    f.write(
        "=" * 70
        + "\n\n"
    )


    f.write(
        "METHOD\n"
    )

    f.write(
        "-" * 70
        + "\n"
    )

    f.write(
        "Project 3 priority targets were integrated with "
        "gene-level pathway annotations derived from "
        "g:Profiler and matched against the pathways "
        "identified in Project 2. Drug and pharmacological "
        "evidence were then incorporated from the corrected "
        "ChEMBL-based Project 3 analysis.\n\n"
    )


    f.write(
        "IMPORTANT INTERPRETATION\n"
    )

    f.write(
        "-" * 70
        + "\n"
    )

    f.write(
        "The analysis identifies computationally prioritized "
        "therapeutic targets and drug/compound candidates. "
        "It does not establish clinical efficacy or demonstrate "
        "that any candidate is effective for OSCC.\n\n"
    )


    f.write(
        "SUMMARY\n"
    )

    f.write(
        "-" * 70
        + "\n"
    )

    f.write(
        f"Targets analyzed: {total_targets}\n"
    )

    f.write(
        f"Targets with pathway evidence: "
        f"{pathway_supported_count}\n"
    )

    f.write(
        f"Targets with direct drug evidence: "
        f"{drug_supported_count}\n"
    )

    f.write(
        f"Targets with both pathway and drug evidence: "
        f"{both_count}\n"
    )

    f.write(
        f"Repurposing candidates: "
        f"{repurposing_count}\n\n"
    )


    f.write(
        "FINAL PRIORITIZATION\n"
    )

    f.write(
        "-" * 70
        + "\n"
    )


    for _, row in integrated.iterrows():

        gene = row[
            "gene_symbol"
        ]

        rank = row[
            "project3_integrated_rank"
        ]

        score = row[
            "integrated_project3_score"
        ]

        pathways = int(
            row[
                "project3_pathway_count"
            ]
        )

        drugs = int(
            row[
                "drug_count"
            ]
        )

        classification = row[
            "integration_class"
        ]


        f.write(
            f"{rank}. {gene} | "
            f"score={score:.4f} | "
            f"pathways={pathways} | "
            f"drugs={drugs} | "
            f"{classification}\n"
        )


    f.write(
        "\nOUTPUT FILES\n"
    )

    f.write(
        "-" * 70
        + "\n"
    )

    f.write(
        f"{PATHWAY_SUMMARY_OUTPUT}\n"
    )

    f.write(
        f"{INTEGRATION_OUTPUT}\n"
    )

    f.write(
        f"{SHORTLIST_OUTPUT}\n"
    )

    f.write(
        f"{FIGURE_OUTPUT}\n"
    )

    f.write(
        f"{REPORT_OUTPUT}\n"
    )


# ------------------------------------------------------------
# 27. Completion
# ------------------------------------------------------------

print("\nFiles created:")

print(PATHWAY_SUMMARY_OUTPUT)
print(INTEGRATION_OUTPUT)
print(SHORTLIST_OUTPUT)
print(FIGURE_OUTPUT)
print(REPORT_OUTPUT)


print("\n" + "=" * 70)
print("PROJECT 3 — SCRIPT 05B COMPLETE")
print("=" * 70)