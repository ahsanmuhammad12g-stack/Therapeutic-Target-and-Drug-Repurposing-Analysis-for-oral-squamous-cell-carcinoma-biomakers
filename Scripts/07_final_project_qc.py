from pathlib import Path
import pandas as pd
import numpy as np
from datetime import datetime

# ================================================================
# PROJECT 3 — SCRIPT 07
# Final quality control, evidence traceability and master results
# ================================================================

print("=" * 70)
print("PROJECT 3 — SCRIPT 07")
print("Final quality control and evidence traceability")
print("=" * 70)

PROJECT3 = Path(
    r"C:\Users\Asif Computer\Documents\Bioinformatics projects\Project 3"
)

RESULTS = PROJECT3 / "Results"

OUT = RESULTS / "Final_Project3_QC"
OUT.mkdir(parents=True, exist_ok=True)

# ----------------------------------------------------------------
# INPUT FILES
# ----------------------------------------------------------------

FILES = {
    "priority_targets":
        RESULTS / "Therapeutic_Target_Assessment"
        / "project3_priority_targets.csv",

    "tractability":
        RESULTS / "Target_Druggability"
        / "project3_actionable_target_shortlist.csv",

    "chembl_verification":
        RESULTS / "Gene_Drug_Interactions"
        / "project3_chembl_target_verification.csv",

    "corrected_drug_interactions":
        RESULTS / "Gene_Drug_Interactions"
        / "project3_corrected_target_drug_summary.csv",

    "repurposing":
        RESULTS / "Drug_Repurposing"
        / "project3_drug_evidence_assessment.csv",

    "pathway_summary":
        RESULTS / "Pathway_Target_Drug_Integration"
        / "project3_target_pathway_summary.csv",

    "integration":
        RESULTS / "Pathway_Target_Drug_Integration"
        / "project3_pathway_target_drug_integration_v2.csv",

    "final_prioritization":
        RESULTS / "Final_Therapeutic_Prioritization"
        / "project3_final_integrated_therapeutic_prioritization.csv",

    "final_target_panel":
        RESULTS / "Final_Therapeutic_Prioritization"
        / "project3_final_therapeutic_target_panel.csv",

    "final_drug_panel":
        RESULTS / "Final_Therapeutic_Prioritization"
        / "project3_final_drug_candidate_panel.csv",
}

print("\nChecking required files...")

missing = []

for name, path in FILES.items():
    if path.exists():
        print(f"[FOUND] {name}: {path.name}")
    else:
        print(f"[MISSING] {name}: {path}")
        missing.append(name)

if missing:
    print("\nERROR: Required files are missing:")
    for x in missing:
        print(" -", x)
    raise SystemExit(1)

# ----------------------------------------------------------------
# LOAD DATA
# ----------------------------------------------------------------

print("\nLoading Project 3 evidence tables...")

dfs = {}

for name, path in FILES.items():
    try:
        dfs[name] = pd.read_csv(path)
        print(
            f"{name}: {len(dfs[name])} records | "
            f"{len(dfs[name].columns)} columns"
        )
    except Exception as e:
        print(f"ERROR loading {name}: {e}")
        raise

# ----------------------------------------------------------------
# HELPER FUNCTIONS
# ----------------------------------------------------------------

def find_gene_column(df):
    candidates = [
        "gene_symbol",
        "gene",
        "symbol",
        "target_gene",
        "target"
    ]

    for c in candidates:
        if c in df.columns:
            return c

    return None


def numeric_column(df, candidates, default=0.0):
    for c in candidates:
        if c in df.columns:
            return pd.to_numeric(
                df[c], errors="coerce"
            ).fillna(default)

    return pd.Series(
        default,
        index=df.index,
        dtype=float
    )


def boolean_column(df, candidates):
    for c in candidates:
        if c in df.columns:
            return (
                df[c]
                .astype(str)
                .str.lower()
                .isin(["true", "1", "yes"])
            )

    return pd.Series(
        False,
        index=df.index
    )


# ----------------------------------------------------------------
# IDENTIFY GENE COLUMNS
# ----------------------------------------------------------------

print("\nIdentifying target columns...")

for name, df in dfs.items():
    gene_col = find_gene_column(df)
    print(f"{name}: gene column = {gene_col}")

# ----------------------------------------------------------------
# ESTABLISH MASTER TARGET LIST
# ----------------------------------------------------------------

priority = dfs["priority_targets"].copy()

priority_gene = find_gene_column(priority)

if priority_gene is None:
    raise ValueError(
        "Could not identify gene column in priority target table."
    )

priority["gene_symbol"] = (
    priority[priority_gene]
    .astype(str)
    .str.upper()
    .str.strip()
)

priority = priority[
    priority["gene_symbol"].notna()
    & (priority["gene_symbol"] != "")
    & (priority["gene_symbol"] != "NAN")
].copy()

priority_genes = priority["gene_symbol"].drop_duplicates().tolist()

print("\nMaster Project 3 target count:", len(priority_genes))
print("Targets:", ", ".join(priority_genes))

# ----------------------------------------------------------------
# INITIALIZE MASTER TABLE
# ----------------------------------------------------------------

master = pd.DataFrame({
    "gene_symbol": priority_genes
})

# ----------------------------------------------------------------
# PROJECT 3 TARGET EVIDENCE
# ----------------------------------------------------------------

priority2 = priority.copy()

priority2["target_evidence_score"] = numeric_column(
    priority2,
    ["target_evidence_score"],
    0
)

priority2["ppi_hub"] = boolean_column(
    priority2,
    ["ppi_hub"]
)

priority2["network_rank"] = numeric_column(
    priority2,
    ["network_rank"],
    np.nan
)

cols = [
    "gene_symbol",
    "target_evidence_score",
    "ppi_hub",
    "network_rank"
]

priority2 = priority2[
    [c for c in cols if c in priority2.columns]
].drop_duplicates("gene_symbol")

master = master.merge(
    priority2,
    on="gene_symbol",
    how="left"
)

# ----------------------------------------------------------------
# TRACTABILITY
# ----------------------------------------------------------------

tract = dfs["tractability"].copy()
tract_gene = find_gene_column(tract)

if tract_gene:
    tract["gene_symbol"] = (
        tract[tract_gene]
        .astype(str)
        .str.upper()
        .str.strip()
    )

    tract["small_molecule_tractable"] = boolean_column(
        tract,
        ["small_molecule_tractable"]
    )

    tract["antibody_tractable"] = boolean_column(
        tract,
        ["antibody_tractable"]
    )

    tract["tractability_evidence_score"] = numeric_column(
        tract,
        ["tractability_evidence_score"],
        0
    )

    tract_cols = [
        "gene_symbol",
        "small_molecule_tractable",
        "antibody_tractable",
        "tractability_evidence_score"
    ]

    tract = tract[
        [c for c in tract_cols if c in tract.columns]
    ].drop_duplicates("gene_symbol")

    master = master.merge(
        tract,
        on="gene_symbol",
        how="left"
    )

# ----------------------------------------------------------------
# CHEMBL TARGET VERIFICATION
# ----------------------------------------------------------------

chembl = dfs["chembl_verification"].copy()
chembl_gene = find_gene_column(chembl)

if chembl_gene:
    chembl["gene_symbol"] = (
        chembl[chembl_gene]
        .astype(str)
        .str.upper()
        .str.strip()
    )

    chembl_cols = [
        "gene_symbol",
        "chembl_id",
        "chembl_target_id",
        "pref_name",
        "target_type",
        "mapping_status",
        "mapping_confidence"
    ]

    available = [
        c for c in chembl_cols
        if c in chembl.columns
    ]

    chembl = chembl[available].drop_duplicates(
        "gene_symbol"
    )

    master = master.merge(
        chembl,
        on="gene_symbol",
        how="left"
    )

# ----------------------------------------------------------------
# CORRECTED CHEmBL DRUG EVIDENCE
# ----------------------------------------------------------------

drug = dfs["corrected_drug_interactions"].copy()
drug_gene = find_gene_column(drug)

if drug_gene:
    drug["gene_symbol"] = (
        drug[drug_gene]
        .astype(str)
        .str.upper()
        .str.strip()
    )

    drug["drug_count"] = numeric_column(
        drug,
        ["drug_count"],
        0
    )

    drug["pharmacological_evidence_score"] = numeric_column(
        drug,
        ["pharmacological_evidence_score"],
        0
    )

    drug["direct_pharmacological_evidence"] = boolean_column(
        drug,
        ["direct_pharmacological_evidence"]
    )

    drug["direct_target_drug_evidence"] = boolean_column(
        drug,
        ["direct_target_drug_evidence"]
    )

    drug_cols = [
        "gene_symbol",
        "drug_count",
        "pharmacological_evidence_score",
        "direct_pharmacological_evidence",
        "direct_target_drug_evidence",
        "therapeutic_evidence_class"
    ]

    available = [
        c for c in drug_cols
        if c in drug.columns
    ]

    drug = drug[available].drop_duplicates(
        "gene_symbol"
    )

    master = master.merge(
        drug,
        on="gene_symbol",
        how="left"
    )

# ----------------------------------------------------------------
# REPURPOSING
# ----------------------------------------------------------------

rep = dfs["repurposing"].copy()
rep_gene = find_gene_column(rep)

if rep_gene:
    rep["gene_symbol"] = (
        rep[rep_gene]
        .astype(str)
        .str.upper()
        .str.strip()
    )

    rep["project3_drug_repurposing_score"] = numeric_column(
        rep,
        ["project3_drug_repurposing_score"],
        0
    )

    rep["repurposing_status"] = (
        rep["repurposing_status"]
        if "repurposing_status" in rep.columns
        else "NOT_IDENTIFIED"
    )

    rep_cols = [
        "gene_symbol",
        "project3_drug_repurposing_score",
        "repurposing_status"
    ]

    rep = rep[
        [c for c in rep_cols if c in rep.columns]
    ].drop_duplicates("gene_symbol")

    master = master.merge(
        rep,
        on="gene_symbol",
        how="left"
    )

# ----------------------------------------------------------------
# PATHWAY EVIDENCE
# ----------------------------------------------------------------

pathway = dfs["pathway_summary"].copy()
path_gene = find_gene_column(pathway)

if path_gene:
    pathway["gene_symbol"] = (
        pathway[path_gene]
        .astype(str)
        .str.upper()
        .str.strip()
    )

    pathway["project3_pathway_count"] = numeric_column(
        pathway,
        ["project3_pathway_count", "pathway_count"],
        0
    )

    pathway_cols = [
        "gene_symbol",
        "project3_pathway_count"
    ]

    pathway = pathway[
        [c for c in pathway_cols if c in pathway.columns]
    ].drop_duplicates("gene_symbol")

    master = master.merge(
        pathway,
        on="gene_symbol",
        how="left"
    )

# ----------------------------------------------------------------
# INTEGRATION EVIDENCE
# ----------------------------------------------------------------

integration = dfs["integration"].copy()
integration_gene = find_gene_column(integration)

if integration_gene:
    integration["gene_symbol"] = (
        integration[integration_gene]
        .astype(str)
        .str.upper()
        .str.strip()
    )

    integration_cols = [
        "gene_symbol",
        "project3_pathway_count",
        "drug_count",
        "pharmacological_evidence_score",
        "integrated_project3_score",
        "integration_class"
    ]

    available = [
        c for c in integration_cols
        if c in integration.columns
    ]

    integration = integration[
        available
    ].drop_duplicates("gene_symbol")

    # Rename overlapping pathway/drug columns
    rename = {}

    if "project3_pathway_count" in integration.columns:
        rename["project3_pathway_count"] = (
            "integration_pathway_count"
        )

    if "drug_count" in integration.columns:
        rename["drug_count"] = (
            "integration_drug_count"
        )

    if "pharmacological_evidence_score" in integration.columns:
        rename["pharmacological_evidence_score"] = (
            "integration_pharmacological_score"
        )

    integration = integration.rename(
        columns=rename
    )

    master = master.merge(
        integration,
        on="gene_symbol",
        how="left"
    )

# ----------------------------------------------------------------
# FINAL PRIORITIZATION
# ----------------------------------------------------------------

final = dfs["final_prioritization"].copy()
final_gene = find_gene_column(final)

if final_gene:
    final["gene_symbol"] = (
        final[final_gene]
        .astype(str)
        .str.upper()
        .str.strip()
    )

    final_cols = [
        "gene_symbol",
        "final_project3_rank",
        "final_integrated_evidence_score",
        "final_therapeutic_class"
    ]

    available = [
        c for c in final_cols
        if c in final.columns
    ]

    final = final[
        available
    ].drop_duplicates("gene_symbol")

    master = master.merge(
        final,
        on="gene_symbol",
        how="left"
    )

# ----------------------------------------------------------------
# CLEAN NUMERIC VALUES
# ----------------------------------------------------------------

numeric_cols = [
    "target_evidence_score",
    "tractability_evidence_score",
    "drug_count",
    "pharmacological_evidence_score",
    "project3_drug_repurposing_score",
    "project3_pathway_count",
    "integration_pathway_count",
    "integration_drug_count",
    "integration_pharmacological_score",
    "integrated_project3_score",
    "final_project3_rank",
    "final_integrated_evidence_score"
]

for c in numeric_cols:
    if c in master.columns:
        master[c] = pd.to_numeric(
            master[c],
            errors="coerce"
        )

# ----------------------------------------------------------------
# DERIVED QC FLAGS
# ----------------------------------------------------------------

master["has_pathway_evidence"] = (
    master.get(
        "project3_pathway_count",
        pd.Series(0, index=master.index)
    ).fillna(0) > 0
)

master["has_direct_drug_evidence"] = (
    master.get(
        "drug_count",
        pd.Series(0, index=master.index)
    ).fillna(0) > 0
)

master["has_repurposing_evidence"] = (
    master.get(
        "project3_drug_repurposing_score",
        pd.Series(0, index=master.index)
    ).fillna(0) > 0
)

master["has_pathway_and_drug"] = (
    master["has_pathway_evidence"]
    & master["has_direct_drug_evidence"]
)

# ----------------------------------------------------------------
# FINAL TARGET CLASSIFICATION CHECK
# ----------------------------------------------------------------

def classify(row):

    if (
        row["has_pathway_and_drug"]
        and row["has_repurposing_evidence"]
    ):
        return "FINAL_INTEGRATED_THERAPEUTIC_CANDIDATE"

    if row["has_pathway_and_drug"]:
        return "TARGET_PATHWAY_DRUG_SUPPORTED"

    if row["has_direct_drug_evidence"]:
        return "DRUG_SUPPORTED_TARGET"

    if row["has_pathway_evidence"]:
        return "PATHWAY_SUPPORTED_TARGET"

    return "TARGET_WITHOUT_INTEGRATED_EVIDENCE"


master["qc_evidence_class"] = master.apply(
    classify,
    axis=1
)

# ----------------------------------------------------------------
# EVIDENCE TRACEABILITY
# ----------------------------------------------------------------

master["evidence_source_target"] = (
    "Project3 Script 01"
)

master["evidence_source_tractability"] = (
    "Project3 Script 02"
)

master["evidence_source_chembl"] = (
    "Project3 Scripts 03A/03B"
)

master["evidence_source_drug"] = (
    "Project3 Script 03B corrected ChEMBL"
)

master["evidence_source_repurposing"] = (
    "Project3 Script 04"
)

master["evidence_source_pathway"] = (
    "Project3 Scripts 05A/05B"
)

master["evidence_source_final"] = (
    "Project3 Script 06"
)

# ----------------------------------------------------------------
# QC CHECKS
# ----------------------------------------------------------------

qc_rows = []

def add_qc(check, value, status, interpretation):
    qc_rows.append({
        "check": check,
        "value": value,
        "status": status,
        "interpretation": interpretation
    })


# Target count
add_qc(
    "Project 3 priority target count",
    len(master),
    "PASS" if len(master) == 10 else "REVIEW",
    "Expected 10 priority targets."
)

# Missing final rankings
missing_final = master[
    master["final_project3_rank"].isna()
] if "final_project3_rank" in master.columns else master

add_qc(
    "Targets with final ranking",
    len(master) - len(missing_final),
    "PASS" if len(missing_final) == 0 else "REVIEW",
    "Every priority target should have a final rank."
)

# Pathway evidence
pathway_count = int(
    master["has_pathway_evidence"].sum()
)

add_qc(
    "Targets with pathway evidence",
    pathway_count,
    "PASS" if pathway_count > 0 else "REVIEW",
    "Pathway evidence should originate from Script 05A/05B."
)

# Direct drugs
drug_count = int(
    master["has_direct_drug_evidence"].sum()
)

add_qc(
    "Targets with direct drug evidence",
    drug_count,
    "PASS" if drug_count == 3 else "REVIEW",
    "Current corrected ChEMBL analysis identifies three direct drug-supported targets."
)

# Pathway + drug
both_count = int(
    master["has_pathway_and_drug"].sum()
)

add_qc(
    "Targets with pathway + direct drug evidence",
    both_count,
    "PASS" if both_count == 3 else "REVIEW",
    "Expected current integrated count is three."
)

# Repurposing
rep_count = int(
    master["has_repurposing_evidence"].sum()
)

add_qc(
    "Repurposing-supported targets",
    rep_count,
    "PASS" if rep_count == 3 else "REVIEW",
    "Expected current repurposing-supported count is three."
)

# Duplicate genes
duplicates = master["gene_symbol"].duplicated().sum()

add_qc(
    "Duplicate target genes",
    int(duplicates),
    "PASS" if duplicates == 0 else "FAIL",
    "Each target should occur once in the master table."
)

# Drug evidence consistency
bad_drug = master[
    master["has_direct_drug_evidence"]
    & (
        master["drug_count"].fillna(0) <= 0
    )
]

add_qc(
    "Drug evidence consistency",
    len(bad_drug),
    "PASS" if len(bad_drug) == 0 else "FAIL",
    "Targets marked drug-supported must have drug_count > 0."
)

# Repurposing consistency
bad_rep = master[
    master["has_repurposing_evidence"]
    & (
        master["project3_drug_repurposing_score"].fillna(0) <= 0
    )
]

add_qc(
    "Repurposing evidence consistency",
    len(bad_rep),
    "PASS" if len(bad_rep) == 0 else "FAIL",
    "Repurposing evidence must have a positive repurposing score."
)

# ----------------------------------------------------------------
# SPECIFIC FINAL CANDIDATE CHECK
# ----------------------------------------------------------------

expected_final = {"MMP1", "PLAU", "LOXL2"}

observed_final = set(
    master.loc[
        master["qc_evidence_class"]
        == "FINAL_INTEGRATED_THERAPEUTIC_CANDIDATE",
        "gene_symbol"
    ]
)

missing_expected = expected_final - observed_final

add_qc(
    "Expected final therapeutic candidates present",
    ", ".join(sorted(observed_final)),
    "PASS" if not missing_expected else "REVIEW",
    "Current expected candidates: MMP1, PLAU and LOXL2."
)

# ----------------------------------------------------------------
# SAVE MASTER TABLE
# ----------------------------------------------------------------

master = master.sort_values(
    by="final_project3_rank",
    na_position="last"
)

master_path = OUT / (
    "project3_master_evidence_table.csv"
)

master.to_csv(
    master_path,
    index=False
)

# --------------------------------------------
# SAVE TRACEABILITY TABLE
# ----------------------------------------------------------------

trace_cols = [
    "gene_symbol",
    "target_evidence_score",
    "tractability_evidence_score",
    "chembl_target_id",
    "chembl_target_name",
    "mapping_status",
    "mapping_confidence",
    "drug_count",
    "pharmacological_evidence_score",
    "project3_drug_repurposing_score",
    "project3_pathway_count",
    "integrated_project3_score",
    "final_project3_rank",
    "final_integrated_evidence_score",
    "final_therapeutic_class",
    "qc_evidence_class"
]

trace_cols = [
    c for c in trace_cols
    if c in master.columns
]

trace = master[trace_cols].copy()

trace_path = OUT / (
    "project3_evidence_traceability.csv"
)

trace.to_csv(
    trace_path,
    index=False
)

# ----------------------------------------------------------------
# FINAL TARGET PANEL
# ----------------------------------------------------------------

final_candidates = master[
    master["qc_evidence_class"]
    == "FINAL_INTEGRATED_THERAPEUTIC_CANDIDATE"
].copy()

final_target_path = OUT / (
    "project3_final_target_panel.csv"
)

final_candidates.to_csv(
    final_target_path,
    index=False
)

# ----------------------------------------------------------------
# DRUG CANDIDATE PANEL
# ----------------------------------------------------------------

drug_candidates = master[
    master["has_repurposing_evidence"]
].copy()

drug_panel_path = OUT / (
    "project3_final_drug_candidate_panel.csv"
)

drug_candidates.to_csv(
    drug_panel_path,
    index=False
)

# ----------------------------------------------------------------
# QC REPORT
# ----------------------------------------------------------------

qc = pd.DataFrame(qc_rows)

qc_path = OUT / (
    "project3_quality_control_report.csv"
)

qc.to_csv(
    qc_path,
    index=False
)

# ----------------------------------------------------------------
# SUMMARY
# ----------------------------------------------------------------

summary_path = OUT / (
    "project3_final_summary.txt"
)

with open(
    summary_path,
    "w",
    encoding="utf-8"
) as f:

    f.write("=" * 70 + "\n")
    f.write("PROJECT 3 — FINAL QUALITY CONTROL SUMMARY\n")
    f.write("=" * 70 + "\n\n")

    f.write(
        f"QC date: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n\n"
    )

    f.write(
        f"Priority targets analyzed: {len(master)}\n"
    )

    f.write(
        f"Targets with pathway evidence: {pathway_count}\n"
    )

    f.write(
        f"Targets with direct drug evidence: {drug_count}\n"
    )

    f.write(
        f"Targets with pathway + drug evidence: {both_count}\n"
    )

    f.write(
        f"Repurposing-supported targets: {rep_count}\n"
    )

    f.write(
        f"Final integrated therapeutic candidates: "
        f"{len(final_candidates)}\n\n"
    )

    f.write("FINAL CANDIDATES\n")
    f.write("-" * 70 + "\n")

    for _, row in final_candidates.iterrows():

        f.write(
            f"{row['gene_symbol']} | "
            f"Final rank={row.get('final_project3_rank', '')} | "
            f"Score={row.get('final_integrated_evidence_score', '')} | "
            f"Drugs={row.get('drug_count', '')} | "
            f"Pathways={row.get('project3_pathway_count', '')}\n"
        )

    f.write("\nQC RESULTS\n")
    f.write("-" * 70 + "\n")

    for _, row in qc.iterrows():

        f.write(
            f"{row['status']:8s} | "
            f"{row['check']} | "
            f"{row['value']}\n"
        )

    f.write("\nSCIENTIFIC INTERPRETATION\n")
    f.write("-" * 70 + "\n")

    f.write(
        "Project 3 identifies computationally prioritized "
        "therapeutic targets and drug-repurposing candidates. "
        "The analysis does not establish clinical efficacy or "
        "therapeutic effectiveness against OSCC.\n\n"
    )

    f.write(
        "The strongest integrated candidates are MMP1, PLAU and LOXL2. "
        "These candidates have combined target, pathway and "
        "pharmacological/repurposing evidence within the computational "
        "framework used in Project 3.\n\n"
    )

    f.write(
        "Targets without direct drug evidence remain biologically "
        "relevant but should not be described as established OSCC "
        "drug targets.\n"
    )

# ----------------------------------------------------------------
# PRINT FINAL RESULTS
# ----------------------------------------------------------------

print("\n" + "=" * 70)
print("PROJECT 3 — FINAL QC RESULTS")
print("=" * 70)

print(f"\nTargets analyzed: {len(master)}")
print(f"Pathway-supported targets: {pathway_count}")
print(f"Direct drug-supported targets: {drug_count}")
print(f"Pathway + drug targets: {both_count}")
print(f"Repurposing-supported targets: {rep_count}")
print(
    f"Final integrated candidates: "
    f"{len(final_candidates)}"
)

print("\nFINAL CANDIDATES:")

if len(final_candidates):

    display_cols = [
        c for c in [
            "final_project3_rank",
            "gene_symbol",
            "final_integrated_evidence_score",
            "drug_count",
            "project3_pathway_count",
            "final_therapeutic_class"
        ]
        if c in final_candidates.columns
    ]

    print(
        final_candidates[
            display_cols
        ].to_string(index=False)
    )

else:
    print("No final integrated candidates detected.")

print("\nQC report:")
print(qc.to_string(index=False))

print("\nCreated files:")
print(master_path)
print(trace_path)
print(final_target_path)
print(drug_panel_path)
print(qc_path)
print(summary_path)

print("\n" + "=" * 70)
print("PROJECT 3 — SCRIPT 07 COMPLETE")
print("=" * 70)