from pathlib import Path
import json
import time
import requests
import pandas as pd


# ============================================================
# PROJECT 3 — SCRIPT 05A
# Project 3 target-to-pathway annotation
#
# Purpose:
# Reconstruct gene-level pathway relationships inside Project 3
# without modifying the completed Project 2 pipeline.
#
# Uses g:Profiler to obtain current gene-to-pathway annotations.
# ============================================================

PROJECT = Path(__file__).resolve().parents[1]

TARGETS = (
    PROJECT
    / "Results"
    / "Therapeutic_Target_Assessment"
    / "project3_priority_targets.csv"
)

ENRICHMENT = (
    PROJECT
    / "Data"
    / "Project2_Input"
    / "functional_enrichment_results.csv"
)

OUTDIR = (
    PROJECT
    / "Results"
    / "Pathway_Target_Drug_Integration"
)

OUTDIR.mkdir(parents=True, exist_ok=True)

ANNOTATION_OUTPUT = (
    OUTDIR
    / "project3_target_pathway_annotations.csv"
)

MATCH_OUTPUT = (
    OUTDIR
    / "project3_target_pathway_matches.csv"
)

RAW_OUTPUT = (
    OUTDIR
    / "gprofiler_target_pathway_raw_responses.json"
)


print("=" * 70)
print("PROJECT 3 — SCRIPT 05A")
print("Project 3 target-to-pathway annotation")
print("=" * 70)


# ------------------------------------------------------------
# 1. Check inputs
# ------------------------------------------------------------

if not TARGETS.exists():
    raise FileNotFoundError(
        f"Missing target file:\n{TARGETS}"
    )

if not ENRICHMENT.exists():
    raise FileNotFoundError(
        f"Missing Project 2 enrichment file:\n{ENRICHMENT}"
    )


# ------------------------------------------------------------
# 2. Load data
# ------------------------------------------------------------

targets = pd.read_csv(TARGETS)
enrichment = pd.read_csv(ENRICHMENT)

if "gene_symbol" not in targets.columns:
    raise ValueError(
        "project3_priority_targets.csv must contain "
        "'gene_symbol'."
    )

if "term_name" not in enrichment.columns:
    raise ValueError(
        "functional_enrichment_results.csv must contain "
        "'term_name'."
    )


targets["gene_symbol"] = (
    targets["gene_symbol"]
    .astype(str)
    .str.upper()
    .str.strip()
)

print(f"\nPriority targets: {len(targets)}")
print(f"Project 2 enrichment terms: {len(enrichment)}")


# ------------------------------------------------------------
# 3. Detect Project 2 pathway source information
# ------------------------------------------------------------

if "source" in enrichment.columns:

    project2_sources = (
        enrichment["source"]
        .dropna()
        .astype(str)
        .str.upper()
        .unique()
        .tolist()
    )

else:

    project2_sources = []


print("\nProject 2 enrichment sources:")

for source in project2_sources:
    print(f"  {source}")


# ------------------------------------------------------------
# 4. g:Profiler API
# ------------------------------------------------------------

GP_URL = (
    "https://biit.cs.ut.ee/gprofiler/api/"
    "gost/profile/"
)


# Query all target genes together.
gene_list = (
    targets["gene_symbol"]
    .drop_duplicates()
    .tolist()
)

payload = {
    "organism": "hsapiens",
    "query": gene_list,
    "sources": [
        "GO:BP",
        "GO:CC",
        "GO:MF",
        "KEGG",
        "REAC",
        "WP"
    ],
    "user_threshold": 1.0,
    "all_results": True,
    "no_iea": False
}


print("\nQuerying g:Profiler...")
print(f"Targets submitted: {len(gene_list)}")


try:

    response = requests.post(
        GP_URL,
        json=payload,
        headers={
            "User-Agent":
            "Project3-OSCC-Therapeutic-Analysis"
        },
        timeout=120
    )

    response.raise_for_status()

    gp_data = response.json()

except Exception as e:

    raise RuntimeError(
        f"g:Profiler query failed:\n{e}"
    )


# ------------------------------------------------------------
# 5. Save raw response
# ------------------------------------------------------------

with open(
    RAW_OUTPUT,
    "w",
    encoding="utf-8"
) as f:

    json.dump(
        gp_data,
        f,
        indent=2
    )


# ------------------------------------------------------------
# 6. Extract results
# ------------------------------------------------------------

results = gp_data.get("result", [])

print(
    f"g:Profiler pathway/term records returned: "
    f"{len(results)}"
)


if not results:

    raise RuntimeError(
        "g:Profiler returned no pathway annotations."
    )


# ------------------------------------------------------------
# 7. Convert g:Profiler results
# ------------------------------------------------------------

annotation_rows = []


for record in results:

    source = record.get("source")
    native = record.get("native")
    name = record.get("name")
    description = record.get("description")

    intersection_size = record.get(
        "intersection_size"
    )

    term_size = record.get(
        "term_size"
    )

    p_value = record.get(
        "p_value"
    )

    intersections = record.get(
        "intersections"
    )

    # g:Profiler's intersection structure corresponds
    # to the submitted query genes.
    if isinstance(intersections, list):

        for index, gene in enumerate(gene_list):

            if index >= len(intersections):
                continue

            intersection = intersections[index]

            if intersection:

                annotation_rows.append({
                    "gene_symbol": gene,
                    "source": source,
                    "term_id": native,
                    "term_name": name,
                    "description": description,
                    "intersection_size":
                        intersection_size,
                    "term_size":
                        term_size,
                    "p_value":
                        p_value,
                    "annotation_source":
                        "gProfiler"
                })


annotations = pd.DataFrame(
    annotation_rows
)


# ------------------------------------------------------------
# 8. Remove duplicates
# ------------------------------------------------------------

if not annotations.empty:

    annotations = (
        annotations
        .drop_duplicates(
            subset=[
                "gene_symbol",
                "source",
                "term_id"
            ]
        )
        .sort_values(
            [
                "gene_symbol",
                "source",
                "p_value"
            ]
        )
    )


annotations.to_csv(
    ANNOTATION_OUTPUT,
    index=False
)


# ------------------------------------------------------------
# 9. Match Project 3 target pathways to Project 2
# ------------------------------------------------------------

enrichment_match = enrichment.copy()

enrichment_match["term_name_norm"] = (
    enrichment_match["term_name"]
    .astype(str)
    .str.lower()
    .str.strip()
)

if "term_id" in enrichment_match.columns:

    enrichment_match["term_id_norm"] = (
        enrichment_match["term_id"]
        .astype(str)
        .str.lower()
        .str.strip()
    )

else:

    enrichment_match["term_id_norm"] = ""


annotations["term_name_norm"] = (
    annotations["term_name"]
    .astype(str)
    .str.lower()
    .str.strip()
)

annotations["term_id_norm"] = (
    annotations["term_id"]
    .astype(str)
    .str.lower()
    .str.strip()
)


match_rows = []


for _, ann in annotations.iterrows():

    # First attempt:
    # exact source + term ID match

    candidates = enrichment_match[
        (
            enrichment_match["term_id_norm"]
            == ann["term_id_norm"]
        )
        &
        (
            enrichment_match["source"]
            .astype(str)
            .str.upper()
            == str(ann["source"]).upper()
        )
    ]


    # Second attempt:
    # exact pathway name match

    if candidates.empty:

        candidates = enrichment_match[
            enrichment_match["term_name_norm"]
            == ann["term_name_norm"]
        ]


    for _, pathway in candidates.iterrows():

        match_rows.append({

            "gene_symbol":
                ann["gene_symbol"],

            "target_pathway_source":
                ann["source"],

            "target_pathway_id":
                ann["term_id"],

            "target_pathway_name":
                ann["term_name"],

            "project2_pathway_source":
                pathway.get("source"),

            "project2_pathway_id":
                pathway.get("term_id"),

            "project2_pathway_name":
                pathway.get("term_name"),

            "project2_p_value":
                pathway.get("p_value"),

            "project2_intersection_size":
                pathway.get("intersection_size"),

            "project2_term_size":
                pathway.get("term_size"),

            "match_method":
                (
                    "SOURCE_AND_TERM_ID"
                    if (
                        str(pathway.get("term_id"))
                        .lower()
                        ==
                        str(ann["term_id"])
                        .lower()
                    )
                    else
                    "TERM_NAME"
                )
        })


matches = pd.DataFrame(match_rows)


if not matches.empty:

    matches = (
        matches
        .drop_duplicates()
        .sort_values(
            [
                "gene_symbol",
                "project2_p_value"
            ]
        )
    )


matches.to_csv(
    MATCH_OUTPUT,
    index=False
)


# ------------------------------------------------------------
# 10. Summary
# ------------------------------------------------------------

genes_annotated = (
    annotations["gene_symbol"]
    .nunique()
    if not annotations.empty
    else 0
)

genes_with_project2_match = (
    matches["gene_symbol"]
    .nunique()
    if not matches.empty
    else 0
)

matched_pathways = (
    matches["project2_pathway_name"]
    .nunique()
    if not matches.empty
    else 0
)


print("\n" + "=" * 70)
print("TARGET–PATHWAY ANNOTATION RESULTS")
print("=" * 70)

print(
    f"\nTargets queried: {len(gene_list)}"
)

print(
    f"Targets with pathway annotations: "
    f"{genes_annotated}"
)

print(
    f"Targets matching Project 2 pathways: "
    f"{genes_with_project2_match}"
)

print(
    f"Matched Project 2 pathways: "
    f"{matched_pathways}"
)

print("\nSaved:")
print(ANNOTATION_OUTPUT)
print(MATCH_OUTPUT)
print(RAW_OUTPUT)

print("\n" + "=" * 70)
print("PROJECT 3 — SCRIPT 05A COMPLETE")
print("=" * 70)