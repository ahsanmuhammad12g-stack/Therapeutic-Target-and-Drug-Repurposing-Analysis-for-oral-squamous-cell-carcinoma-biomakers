from pathlib import Path
import pandas as pd
import requests
import json
import time


# ============================================================
# PROJECT 3 — SCRIPT 03B
# Corrected ChEMBL drug/compound interaction analysis
# ============================================================

PROJECT = Path(__file__).resolve().parents[1]

INPUT = (
    PROJECT
    / "Results"
    / "Target_Druggability"
    / "project3_actionable_target_shortlist.csv"
)

OUTDIR = (
    PROJECT
    / "Results"
    / "Gene_Drug_Interactions"
)

OUTDIR.mkdir(parents=True, exist_ok=True)


INTERACTION_OUTPUT = (
    OUTDIR
    / "project3_corrected_gene_drug_interactions.csv"
)

SUMMARY_OUTPUT = (
    OUTDIR
    / "project3_corrected_target_drug_summary.csv"
)

RAW_OUTPUT = (
    OUTDIR
    / "chembl_corrected_target_mechanism_raw_responses.json"
)

SUMMARY_TXT = (
    OUTDIR
    / "project3_corrected_gene_drug_summary.txt"
)


print("=" * 70)
print("PROJECT 3 — SCRIPT 03B")
print("Corrected ChEMBL drug/compound interaction analysis")
print("=" * 70)


# ------------------------------------------------------------
# 1. Check input
# ------------------------------------------------------------

if not INPUT.exists():
    raise FileNotFoundError(
        f"Missing input file: {INPUT}"
    )

targets = pd.read_csv(INPUT)

print(f"\nPriority targets loaded: {len(targets)}")


if "gene_symbol" not in targets.columns:
    raise ValueError(
        f"'gene_symbol' missing.\n"
        f"Columns: {list(targets.columns)}"
    )


# ------------------------------------------------------------
# 2. Verified target mapping
#
# Only mappings that can reasonably represent the actual
# protein encoded by the Project 2 gene are used.
#
# Generic collagen / laminin complex targets are deliberately
# excluded from direct gene-drug attribution.
# ------------------------------------------------------------

VERIFIED_TARGETS = {

    "MMP1": {
        "chembl_id": "CHEMBL332",
        "target_name": "Interstitial collagenase",
        "mapping_confidence": "HIGH"
    },

    "SERPINE1": {
        # PAI-1, NOT SERPINE1 mRNA-binding protein 1
        "chembl_id": "CHEMBL2155",
        "target_name": "Plasminogen activator inhibitor 1",
        "mapping_confidence": "HIGH"
    },

    "INHBA": {
        "chembl_id": "CHEMBL3588734",
        "target_name": "Inhibin beta A chain",
        "mapping_confidence": "HIGH"
    },

    "LOXL2": {
        "chembl_id": "CHEMBL3714029",
        "target_name": "Lysyl oxidase homolog 2",
        "mapping_confidence": "HIGH"
    },

    "PLAU": {
        "chembl_id": "CHEMBL3286",
        "target_name": "Urokinase-type plasminogen activator",
        "mapping_confidence": "HIGH"
    },

    "PLAUR": {
        "chembl_id": "CHEMBL4883",
        "target_name": (
            "Urokinase plasminogen activator "
            "surface receptor"
        ),
        "mapping_confidence": "HIGH"
    },

}


# ------------------------------------------------------------
# 3. Explicitly excluded generic complex mappings
# ------------------------------------------------------------

EXCLUDED_TARGETS = {

    "LAMC2": (
        "ChEMBL result resolved only to a generic "
        "laminin protein-complex group"
    ),

    "COL11A1": (
        "ChEMBL result resolved only to a generic "
        "collagen protein-complex group"
    ),

    "COL4A1": (
        "ChEMBL result resolved only to a generic "
        "collagen protein-complex group"
    ),

    "COL4A2": (
        "ChEMBL result resolved only to a generic "
        "collagen protein-complex group"
    ),

}


# ------------------------------------------------------------
# 4. ChEMBL API
# ------------------------------------------------------------

BASE_URL = (
    "https://www.ebi.ac.uk/chembl/api/data"
)

session = requests.Session()

session.headers.update({
    "User-Agent":
        "Project3-OSCC-Bioinformatics/1.0"
})


# ------------------------------------------------------------
# 5. Retrieve mechanism records
# ------------------------------------------------------------

all_interactions = []
raw_responses = {}

summary_rows = []


for gene in targets["gene_symbol"].dropna().astype(str):

    gene = gene.strip().upper()

    print(f"\nProcessing {gene}...")


    # --------------------------------------------------------
    # Excluded generic targets
    # --------------------------------------------------------

    if gene in EXCLUDED_TARGETS:

        reason = EXCLUDED_TARGETS[gene]

        print(
            f"Excluded from direct drug attribution: "
            f"{reason}"
        )

        summary_rows.append({

            "gene_symbol": gene,

            "chembl_target_id": None,

            "chembl_target_name": None,

            "mapping_confidence": "EXCLUDED",

            "mapping_status":
                "GENERIC_COMPLEX_NOT_ATTRIBUTED",

            "drug_count": 0,

            "approved_drug_count": 0,

            "clinical_candidate_count": 0,

            "pharmacological_evidence_score": 0.0,

            "therapeutic_evidence_class":
                "NO_GENE_SPECIFIC_DRUG_EVIDENCE"

        })

        continue


    # --------------------------------------------------------
    # Verified target
    # --------------------------------------------------------

    if gene not in VERIFIED_TARGETS:

        print(
            f"No verified target mapping for {gene}"
        )

        summary_rows.append({

            "gene_symbol": gene,

            "chembl_target_id": None,

            "chembl_target_name": None,

            "mapping_confidence": "NONE",

            "mapping_status":
                "TARGET_MAPPING_NOT_CONFIRMED",

            "drug_count": 0,

            "approved_drug_count": 0,

            "clinical_candidate_count": 0,

            "pharmacological_evidence_score": 0.0,

            "therapeutic_evidence_class":
                "TARGET_MAPPING_NOT_CONFIRMED"

        })

        continue


    target_info = VERIFIED_TARGETS[gene]

    chembl_id = target_info["chembl_id"]

    target_name = target_info["target_name"]


    print(
        f"ChEMBL target: {chembl_id}"
    )

    print(
        f"Target: {target_name}"
    )


    # --------------------------------------------------------
    # Query mechanisms
    # --------------------------------------------------------

    url = (
        f"{BASE_URL}/mechanism.json"
    )

    try:

        response = session.get(
            url,
            params={
                "target_chembl_id": chembl_id,
                "limit": 1000
            },
            timeout=30
        )

        response.raise_for_status()

        data = response.json()

        raw_responses[gene] = data

        mechanisms = data.get(
            "mechanisms",
            []
        )

        print(
            f"Mechanism records: "
            f"{len(mechanisms)}"
        )


    except Exception as e:

        print(
            f"Mechanism query failed for "
            f"{gene}: {e}"
        )

        raw_responses[gene] = {
            "error": str(e)
        }

        mechanisms = []


    # --------------------------------------------------------
    # Parse mechanisms
    # --------------------------------------------------------

    unique_drugs = {}

    for mechanism in mechanisms:

        molecule_id = mechanism.get(
            "molecule_chembl_id"
        )

        mechanism_of_action = mechanism.get(
            "mechanism_of_action"
        )

        action_type = mechanism.get(
            "action_type"
        )

        if not molecule_id:
            continue

        unique_drugs[molecule_id] = {

            "molecule_chembl_id":
                molecule_id,

            "mechanism_of_action":
                mechanism_of_action,

            "action_type":
                action_type

        }


    # --------------------------------------------------------
    # Drug-level records
    # --------------------------------------------------------

    for molecule_id, drug_info in (
        unique_drugs.items()
    ):

        all_interactions.append({

            "gene_symbol": gene,

            "chembl_target_id":
                chembl_id,

            "chembl_target_name":
                target_name,

            "mapping_confidence":
                target_info[
                    "mapping_confidence"
                ],

            "molecule_chembl_id":
                molecule_id,

            "mechanism_of_action":
                drug_info[
                    "mechanism_of_action"
                ],

            "action_type":
                drug_info[
                    "action_type"
                ],

        })


    # --------------------------------------------------------
    # Summary
    # --------------------------------------------------------

    drug_count = len(unique_drugs)

    # ChEMBL mechanism records do not automatically mean
    # regulatory approval. Therefore approval status is NOT
    # inferred here.
    #
    # It will be assessed separately using authoritative
    # regulatory/pharmacological sources.

    if drug_count > 0:

        evidence_score = 1.0

        evidence_class = (
            "CHEMBL_MECHANISM_EVIDENCE"
        )

    else:

        evidence_score = 0.0

        evidence_class = (
            "NO_CHEMBL_MECHANISM_IDENTIFIED"
        )


    summary_rows.append({

        "gene_symbol": gene,

        "chembl_target_id":
            chembl_id,

        "chembl_target_name":
            target_name,

        "mapping_confidence":
            target_info[
                "mapping_confidence"
            ],

        "mapping_status":
            "VERIFIED_PROTEIN_TARGET",

        "drug_count":
            drug_count,

        "approved_drug_count":
            None,

        "clinical_candidate_count":
            None,

        "pharmacological_evidence_score":
            evidence_score,

        "therapeutic_evidence_class":
            evidence_class

    })


    time.sleep(0.5)


# ------------------------------------------------------------
# 6. Save interaction table
# ------------------------------------------------------------

interactions = pd.DataFrame(
    all_interactions
)

interactions.to_csv(
    INTERACTION_OUTPUT,
    index=False
)


# ------------------------------------------------------------
# 7. Save summary
# ------------------------------------------------------------

summary = pd.DataFrame(
    summary_rows
)

summary = summary.sort_values(
    [
        "pharmacological_evidence_score",
        "drug_count"
    ],
    ascending=[
        False,
        False
    ]
).reset_index(drop=True)

summary[
    "project3_therapeutic_rank"
] = (
    summary.index + 1
)


summary.to_csv(
    SUMMARY_OUTPUT,
    index=False
)


# ------------------------------------------------------------
# 8. Save raw responses
# ------------------------------------------------------------

with open(
    RAW_OUTPUT,
    "w",
    encoding="utf-8"
) as f:

    json.dump(
        raw_responses,
        f,
        indent=2
    )


# ------------------------------------------------------------
# 9. Write scientific summary
# ------------------------------------------------------------

with open(
    SUMMARY_TXT,
    "w",
    encoding="utf-8"
) as f:

    f.write(
        "PROJECT 3 — CORRECTED GENE–DRUG ANALYSIS\n"
    )

    f.write("=" * 70 + "\n\n")

    f.write(
        "Drug associations were assigned only when a "
        "ChEMBL target could reasonably represent the "
        "specific protein encoded by the Project 2 gene.\n\n"
    )

    f.write(
        "Generic collagen and laminin protein-complex "
        "records were excluded from direct gene-level "
        "drug attribution.\n\n"
    )

    f.write(
        "ChEMBL mechanism evidence does not by itself "
        "establish regulatory approval, clinical efficacy, "
        "or OSCC therapeutic effectiveness.\n\n"
    )

    f.write(
        "Target summary:\n"
    )

    f.write("-" * 70 + "\n")

    for _, row in summary.iterrows():

        f.write(
            f"{row['project3_therapeutic_rank']}. "
            f"{row['gene_symbol']} | "
            f"ChEMBL={row['chembl_target_id']} | "
            f"drugs={row['drug_count']} | "
            f"{row['therapeutic_evidence_class']}\n"
        )


# ------------------------------------------------------------
# 10. Terminal output
# ------------------------------------------------------------

print("\n" + "=" * 70)
print("CORRECTED THERAPEUTIC TARGET RESULTS")
print("=" * 70)

display_columns = [

    "project3_therapeutic_rank",

    "gene_symbol",

    "chembl_target_id",

    "drug_count",

    "pharmacological_evidence_score",

    "therapeutic_evidence_class"

]

print(
    summary[
        display_columns
    ].to_string(index=False)
)


print("\nSaved:")
print(INTERACTION_OUTPUT)
print(SUMMARY_OUTPUT)
print(RAW_OUTPUT)
print(SUMMARY_TXT)


print("\n" + "=" * 70)
print("PROJECT 3 — SCRIPT 03B COMPLETE")
print("=" * 70)