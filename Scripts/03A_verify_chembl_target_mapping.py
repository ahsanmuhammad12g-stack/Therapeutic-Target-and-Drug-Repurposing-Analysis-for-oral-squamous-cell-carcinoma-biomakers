from pathlib import Path
import pandas as pd
import requests
import time


# ============================================================
# PROJECT 3 — SCRIPT 03A
# ChEMBL target identity verification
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

OUTPUT = OUTDIR / "project3_chembl_target_verification.csv"
RAW_OUTPUT = OUTDIR / "chembl_target_search_raw_responses.json"


print("=" * 65)
print("PROJECT 3 — SCRIPT 03A")
print("ChEMBL target identity verification")
print("=" * 65)


# ------------------------------------------------------------
# 1. Check input
# ------------------------------------------------------------

if not INPUT.exists():
    raise FileNotFoundError(
        f"Missing input file: {INPUT}"
    )

targets = pd.read_csv(INPUT)

print(f"\nTargets loaded: {len(targets)}")


if "gene_symbol" not in targets.columns:
    raise ValueError(
        f"'gene_symbol' column missing.\n"
        f"Columns: {list(targets.columns)}"
    )


# ------------------------------------------------------------
# 2. ChEMBL API
# ------------------------------------------------------------

BASE_URL = (
    "https://www.ebi.ac.uk/chembl/api/data"
)

session = requests.Session()

session.headers.update({
    "User-Agent": "Project3-OSCC-Bioinformatics/1.0"
})


# ------------------------------------------------------------
# 3. Search ChEMBL targets
# ------------------------------------------------------------

results = []
raw_responses = {}


for gene in targets["gene_symbol"].dropna().astype(str):

    gene = gene.strip().upper()

    print(f"\nSearching ChEMBL for {gene}...")

    record = {
        "gene_symbol": gene,
        "chembl_id": None,
        "pref_name": None,
        "target_type": None,
        "organism": None,
        "target_components": None,
        "mapping_status": "NOT_RESOLVED",
        "mapping_confidence": "NONE",
    }

    try:

        url = (
            f"{BASE_URL}/target/search.json"
        )

        response = session.get(
            url,
            params={
                "q": gene,
                "limit": 50
            },
            timeout=30
        )

        response.raise_for_status()

        data = response.json()

        raw_responses[gene] = data

        target_list = data.get(
            "targets",
            []
        )

        print(
            f"ChEMBL search results: "
            f"{len(target_list)}"
        )

        # ----------------------------------------------------
        # Filter candidates
        # ----------------------------------------------------

        candidates = []

        for target in target_list:

            chembl_id = target.get(
                "target_chembl_id"
            )

            pref_name = str(
                target.get(
                    "pref_name",
                    ""
                )
            )

            target_type = str(
                target.get(
                    "target_type",
                    ""
                )
            )

            organism = str(
                target.get(
                    "organism",
                    ""
                )
            )

            candidates.append({
                "target_chembl_id": chembl_id,
                "pref_name": pref_name,
                "target_type": target_type,
                "organism": organism,
            })


        # ----------------------------------------------------
        # Score candidate target identity
        # ----------------------------------------------------

        scored = []

        for candidate in candidates:

            score = 0

            name = candidate["pref_name"].upper()

            target_type = candidate[
                "target_type"
            ].upper()

            organism = candidate[
                "organism"
            ].upper()


            # Exact gene symbol in preferred name
            if name == gene:
                score += 100


            # Gene symbol appears as a token
            name_tokens = (
                name
                .replace("-", " ")
                .replace("_", " ")
                .replace("/", " ")
                .split()
            )

            if gene in name_tokens:
                score += 50


            # Human target
            if organism == "HOMO SAPIENS":
                score += 30


            # Prefer single-protein targets
            if target_type == "SINGLE PROTEIN":
                score += 20


            scored.append({
                **candidate,
                "identity_score": score
            })


        scored = sorted(
            scored,
            key=lambda x: x["identity_score"],
            reverse=True
        )


        # ----------------------------------------------------
        # Select only convincing mapping
        # ----------------------------------------------------

        if scored:

            best = scored[0]

            record[
                "chembl_id"
            ] = best[
                "target_chembl_id"
            ]

            record[
                "pref_name"
            ] = best[
                "pref_name"
            ]

            record[
                "target_type"
            ] = best[
                "target_type"
            ]

            record[
                "organism"
            ] = best[
                "organism"
            ]

            record[
                "target_components"
            ] = len(scored)


            if best["identity_score"] >= 100:

                record[
                    "mapping_status"
                ] = "HIGH_CONFIDENCE"

                record[
                    "mapping_confidence"
                ] = "HIGH"


            elif best["identity_score"] >= 50:

                record[
                    "mapping_status"
                ] = "PROVISIONAL"

                record[
                    "mapping_confidence"
                ] = "MEDIUM"


            else:

                record[
                    "mapping_status"
                ] = "REVIEW_REQUIRED"

                record[
                    "mapping_confidence"
                ] = "LOW"


            print(
                f"Best target: "
                f"{best['target_chembl_id']} | "
                f"{best['pref_name']} | "
                f"{best['target_type']} | "
                f"score={best['identity_score']}"
            )

        else:

            print(
                f"No ChEMBL target found for {gene}"
            )


    except Exception as e:

        print(
            f"ChEMBL search failed for {gene}: {e}"
        )

        record[
            "mapping_status"
        ] = "API_ERROR"


    results.append(record)

    time.sleep(0.5)


# ------------------------------------------------------------
# 4. Save verification table
# ------------------------------------------------------------

verification = pd.DataFrame(results)

verification.to_csv(
    OUTPUT,
    index=False
)


# ------------------------------------------------------------
# 5. Save raw responses
# ------------------------------------------------------------

import json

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
# 6. Summary
# ------------------------------------------------------------

print("\n" + "=" * 65)
print("TARGET MAPPING SUMMARY")
print("=" * 65)

print(
    verification[
        [
            "gene_symbol",
            "chembl_id",
            "pref_name",
            "target_type",
            "mapping_status",
            "mapping_confidence"
        ]
    ].to_string(index=False)
)


print("\nMapping counts:")

print(
    verification[
        "mapping_status"
    ].value_counts()
)


print("\nSaved:")
print(OUTPUT)
print(RAW_OUTPUT)


print("\n" + "=" * 65)
print("PROJECT 3 — SCRIPT 03A COMPLETE")
print("=" * 65)