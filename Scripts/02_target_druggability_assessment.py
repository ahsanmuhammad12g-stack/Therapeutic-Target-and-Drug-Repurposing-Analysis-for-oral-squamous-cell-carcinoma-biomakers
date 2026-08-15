from pathlib import Path
import json
import time
import requests
import pandas as pd
import matplotlib.pyplot as plt


# ============================================================
# PROJECT 3 — SCRIPT 02
# Target druggability and tractability assessment
# ============================================================

PROJECT = Path(__file__).resolve().parents[1]

INPUT = (
    PROJECT
    / "Results"
    / "Therapeutic_Target_Assessment"
    / "project3_priority_targets.csv"
)

OUTDIR = PROJECT / "Results" / "Target_Druggability"
OUTDIR.mkdir(parents=True, exist_ok=True)

OPENTARGETS_API = (
    "https://api.platform.opentargets.org/api/v4/graphql"
)

ENSEMBL_LOOKUP = (
    "https://rest.ensembl.org/xrefs/symbol/homo_sapiens/"
)


print("=" * 65)
print("PROJECT 3 — SCRIPT 02")
print("Target druggability and tractability assessment")
print("=" * 65)


# ------------------------------------------------------------
# 1. Check input
# ------------------------------------------------------------

if not INPUT.exists():
    raise FileNotFoundError(
        f"Missing input file: {INPUT}"
    )

targets = pd.read_csv(INPUT)

print("\nInput file:")
print(INPUT)

print(
    f"\nPriority targets loaded: {len(targets)}"
)


if "gene_symbol" not in targets.columns:
    raise ValueError(
        "'gene_symbol' column missing."
    )


targets["gene_symbol"] = (
    targets["gene_symbol"]
    .astype(str)
    .str.upper()
    .str.strip()
)


# ------------------------------------------------------------
# 2. Known confirmed Ensembl IDs
#
# These are used as fallback values if Ensembl REST
# temporarily times out.
# ------------------------------------------------------------

KNOWN_ENSEMBL = {
    "INHBA": "ENSG00000122641",
    "COL11A1": "ENSG00000060718",
    "PLAUR": "ENSG00000011422",
}


# ------------------------------------------------------------
# 3. Ensembl mapping
# ------------------------------------------------------------

session = requests.Session()

session.headers.update({
    "User-Agent":
        "Project3-OSCC-Bioinformatics/1.0"
})


def get_ensembl_id(symbol):

    # First use confirmed mapping where available.
    if symbol in KNOWN_ENSEMBL:
        return KNOWN_ENSEMBL[symbol]

    url = ENSEMBL_LOOKUP + symbol

    for attempt in range(3):

        try:

            response = session.get(
                url,
                headers={
                    "Content-Type":
                        "application/json",
                    "Accept":
                        "application/json"
                },
                timeout=60
            )

            if response.status_code != 200:
                time.sleep(2)
                continue

            data = response.json()

            for item in data:

                identifier = item.get(
                    "id",
                    ""
                )

                if (
                    item.get("type") == "gene"
                    and identifier.startswith("ENSG")
                ):
                    return identifier

            for item in data:

                identifier = item.get(
                    "id",
                    ""
                )

                if identifier.startswith("ENSG"):
                    return identifier

        except Exception as e:

            print(
                f"Attempt {attempt + 1}/3 failed "
                f"for {symbol}: {e}"
            )

            time.sleep(2)

    return None


print("\nMapping genes to Ensembl IDs...")

ensembl_ids = []

for gene in targets["gene_symbol"]:

    ensembl_id = get_ensembl_id(gene)

    ensembl_ids.append(
        ensembl_id
    )

    print(
        f"{gene}: {ensembl_id}"
    )


targets["ensembl_id"] = ensembl_ids


# ------------------------------------------------------------
# 4. Check mapping completeness
# ------------------------------------------------------------

missing_mapping = targets[
    targets["ensembl_id"].isna()
]["gene_symbol"].tolist()


if missing_mapping:

    raise RuntimeError(
        "The following targets could not be mapped "
        f"to Ensembl IDs: {missing_mapping}"
    )


print(
    f"\nEnsembl mapping complete: "
    f"{len(targets)}/{len(targets)}"
)


# ------------------------------------------------------------
# 5. Open Targets query
# ------------------------------------------------------------

QUERY = """
query targetInfo($ensemblId: String!) {

    target(ensemblId: $ensemblId) {

        id
        approvedSymbol
        approvedName
        biotype

        tractability {
            label
            modality
            value
        }
    }
}
"""


def query_open_targets(ensembl_id):

    if not isinstance(
        ensembl_id,
        str
    ):
        return None

    if not ensembl_id.startswith("ENSG"):
        return None

    response = session.post(
        OPENTARGETS_API,
        json={
            "query": QUERY,
            "variables": {
                "ensemblId": ensembl_id
            }
        },
        timeout=60
    )

    response.raise_for_status()

    data = response.json()

    if "errors" in data:

        print(
            "Open Targets returned errors:"
        )

        print(
            data["errors"]
        )

        return None

    return (
        data
        .get("data", {})
        .get("target")
    )


# ------------------------------------------------------------
# 6. Query all targets
# ------------------------------------------------------------

print("\nQuerying Open Targets...")

records = []
raw_responses = {}

for _, row in targets.iterrows():

    gene = row["gene_symbol"]
    ensembl_id = row["ensembl_id"]

    print(
        f"Querying {gene} ({ensembl_id})..."
    )

    try:

        target_data = query_open_targets(
            ensembl_id
        )

    except Exception as e:

        print(
            f"Open Targets query failed for "
            f"{gene}: {e}"
        )

        target_data = None


    raw_responses[gene] = target_data


    if target_data is None:

        records.append({

            "gene_symbol":
                gene,

            "ensembl_id":
                ensembl_id,

            "approved_name":
                None,

            "biotype":
                None,

            "tractability_records":
                0,

            "small_molecule_tractable":
                None,

            "antibody_tractable":
                None,

            "other_modality_tractable":
                None,

            "target_found":
                False,

            "tractability_query_status":
                "NOT_RESOLVED"

        })

        continue


    tractability = (
        target_data.get(
            "tractability"
        )
        or []
    )


    small_molecule = False
    antibody = False
    other_modality = False


    for item in tractability:

        value = item.get(
            "value"
        )

        modality = str(
            item.get(
                "modality",
                ""
            )
        ).upper()


        if value is True:

            if modality in [
                "SMALL MOLECULE",
                "SM"
            ]:

                small_molecule = True

            elif modality in [
                "ANTIBODY",
                "AB"
            ]:

                antibody = True

            elif modality:

                other_modality = True


    records.append({

        "gene_symbol":
            gene,

        "ensembl_id":
            ensembl_id,

        "approved_name":
            target_data.get(
                "approvedName"
            ),

        "biotype":
            target_data.get(
                "biotype"
            ),

        "tractability_records":
            len(tractability),

        "small_molecule_tractable":
            small_molecule,

        "antibody_tractable":
            antibody,

        "other_modality_tractable":
            other_modality,

        "target_found":
            True,

        "tractability_query_status":
            "RESOLVED"

    })


    time.sleep(0.5)


tractability = pd.DataFrame(
    records
)


# ------------------------------------------------------------
# 7. Merge Project 2/3 evidence
# ------------------------------------------------------------

evidence_columns = [
    "gene_symbol",
    "project3_target_rank",
    "target_evidence_score",
    "target_class",
    "validation_strength",
    "ppi_hub",
    "network_rank"
]

evidence_columns = [
    c
    for c in evidence_columns
    if c in targets.columns
]


assessment = targets[
    evidence_columns
].merge(
    tractability,
    on="gene_symbol",
    how="left"
)


# ------------------------------------------------------------
# 8. Tractability classification
# ------------------------------------------------------------

def classify_tractability(row):

    if row["tractability_query_status"] != "RESOLVED":
        return "NOT_RESOLVED"

    if bool(
        row["small_molecule_tractable"]
    ):
        return "SMALL_MOLECULE_TRACTABLE"

    if bool(
        row["antibody_tractable"]
    ):
        return "ANTIBODY_TRACTABLE"

    if bool(
        row["other_modality_tractable"]
    ):
        return "OTHER_MODALITY_TRACTABLE"

    return "NO_TRACTABILITY_FLAG"


assessment[
    "tractability_class"
] = assessment.apply(
    classify_tractability,
    axis=1
)


# ------------------------------------------------------------
# 9. Tractability evidence score
# ------------------------------------------------------------

assessment[
    "tractability_evidence_score"
] = 0.0


resolved = (
    assessment[
        "tractability_query_status"
    ] == "RESOLVED"
)


assessment.loc[
    resolved
    &
    assessment[
        "small_molecule_tractable"
    ].fillna(False),
    "tractability_evidence_score"
] = 1.0


assessment.loc[
    resolved
    &
    ~assessment[
        "small_molecule_tractable"
    ].fillna(False)
    &
    assessment[
        "antibody_tractable"
    ].fillna(False),
    "tractability_evidence_score"
] = 0.8


assessment.loc[
    resolved
    &
    ~assessment[
        "small_molecule_tractable"
    ].fillna(False)
    &
    ~assessment[
        "antibody_tractable"
    ].fillna(False)
    &
    assessment[
        "other_modality_tractable"
    ].fillna(False),
    "tractability_evidence_score"
] = 0.6


# ------------------------------------------------------------
# 10. Integrated target actionability score
# ------------------------------------------------------------

assessment[
    "project3_target_actionability_score"
] = (
    0.70
    * pd.to_numeric(
        assessment[
            "target_evidence_score"
        ],
        errors="coerce"
    ).fillna(0)
    +
    0.30
    * assessment[
        "tractability_evidence_score"
    ]
)


# ------------------------------------------------------------
# 11. Rank
# ------------------------------------------------------------

assessment = assessment.sort_values(
    "project3_target_actionability_score",
    ascending=False
).reset_index(
    drop=True
)


assessment[
    "project3_actionability_rank"
] = (
    assessment.index + 1
)


# ------------------------------------------------------------
# 12. Save raw API response
# ------------------------------------------------------------

raw_output = (
    OUTDIR
    / "opentargets_target_responses.json"
)

with open(
    raw_output,
    "w",
    encoding="utf-8"
) as f:

    json.dump(
        raw_responses,
        f,
        indent=2
    )


# ------------------------------------------------------------
# 13. Save full assessment
# ------------------------------------------------------------

output_csv = (
    OUTDIR
    / "project3_target_druggability_assessment.csv"
)

assessment.to_csv(
    output_csv,
    index=False
)


# ------------------------------------------------------------
# 14. Save tractable target shortlist
# ------------------------------------------------------------

shortlist = assessment[
    assessment[
        "tractability_class"
    ].isin(
        [
            "SMALL_MOLECULE_TRACTABLE",
            "ANTIBODY_TRACTABLE",
            "OTHER_MODALITY_TRACTABLE"
        ]
    )
].copy()


shortlist_output = (
    OUTDIR
    / "project3_actionable_target_shortlist.csv"
)

shortlist.to_csv(
    shortlist_output,
    index=False
)


# ------------------------------------------------------------
# 15. Create figure
# ------------------------------------------------------------

plot_data = assessment.head(10).copy()

plot_data = plot_data.sort_values(
    "project3_target_actionability_score"
)


plt.figure(
    figsize=(11, 7)
)

plt.barh(
    plot_data["gene_symbol"],
    plot_data[
        "project3_target_actionability_score"
    ]
)

plt.xlabel(
    "Integrated target actionability score"
)

plt.ylabel(
    "Target"
)

plt.title(
    "Project 3 — Target Actionability Assessment"
)

plt.grid(
    axis="x",
    alpha=0.25
)

plt.tight_layout()


figure_output = (
    OUTDIR
    / "project3_target_actionability.png"
)

plt.savefig(
    figure_output,
    dpi=300,
    bbox_inches="tight"
)

plt.close()


# ------------------------------------------------------------
# 16. Summary
# ------------------------------------------------------------

summary_output = (
    OUTDIR
    / "project3_target_druggability_summary.txt"
)


resolved_count = int(
    (
        assessment[
            "tractability_query_status"
        ]
        == "RESOLVED"
    ).sum()
)


small_count = int(
    assessment[
        "small_molecule_tractable"
    ]
    .fillna(False)
    .sum()
)


antibody_count = int(
    assessment[
        "antibody_tractable"
    ]
    .fillna(False)
    .sum()
)


with open(
    summary_output,
    "w",
    encoding="utf-8"
) as f:

    f.write(
        "PROJECT 3 — TARGET DRUGGABILITY AND TRACTABILITY\n"
    )

    f.write("=" * 65 + "\n\n")

    f.write(
        "This analysis evaluates target tractability "
        "using Open Targets annotations.\n\n"
    )

    f.write(
        "Tractability is not equivalent to drug efficacy, "
        "clinical benefit, or OSCC-specific therapeutic activity.\n\n"
    )

    f.write(
        f"Targets assessed: {len(assessment)}\n"
    )

    f.write(
        f"Targets resolved: {resolved_count}\n"
    )

    f.write(
        f"Small-molecule tractability flags: "
        f"{small_count}\n"
    )

    f.write(
        f"Antibody tractability flags: "
        f"{antibody_count}\n\n"
    )

    f.write(
        "Top targets:\n"
    )

    for _, row in assessment.head(10).iterrows():

        f.write(
            f"{row['project3_actionability_rank']}. "
            f"{row['gene_symbol']} — "
            f"{row['tractability_class']} — "
            f"score="
            f"{row['project3_target_actionability_score']:.3f}\n"
        )


# ------------------------------------------------------------
# 17. Terminal output
# ------------------------------------------------------------

print("\nAssessment complete.")

print(
    f"Targets assessed: {len(assessment)}"
)

print(
    f"Targets resolved: {resolved_count}"
)

print(
    f"Small-molecule tractability flags: "
    f"{small_count}"
)

print(
    f"Antibody tractability flags: "
    f"{antibody_count}"
)


display_columns = [
    "project3_actionability_rank",
    "gene_symbol",
    "tractability_class",
    "small_molecule_tractable",
    "antibody_tractable",
    "target_evidence_score",
    "tractability_evidence_score",
    "project3_target_actionability_score"
]

display_columns = [
    c
    for c in display_columns
    if c in assessment.columns
]


print("\nTop target results:")

print(
    assessment[
        display_columns
    ]
    .head(10)
    .to_string(index=False)
)


print("\nCreated files:")
print(output_csv)
print(shortlist_output)
print(raw_output)
print(figure_output)
print(summary_output)


print("\n" + "=" * 65)
print("PROJECT 3 — SCRIPT 02 COMPLETE")
print("=" * 65)