# Project 3 — Therapeutic Target and Drug Repurposing Analysis

## Overview

Project 3 integrates therapeutic target prioritization, target tractability,
ChEMBL pharmacological evidence, drug repurposing evidence, pathway annotation,
pathway–target–drug integration, and final therapeutic prioritization.

The final analysis identifies three primary therapeutic candidates:

1. **MMP1**
2. **PLAU**
3. **LOXL2**

These targets are supported by the strongest combination of target priority,
pathway evidence, direct pharmacological evidence, and repurposing evidence
within the Project 3 scoring framework.

## Evidence workflow

```text
Project 2 enrichment
        |
        v
Priority target assessment
        |
        v
Target tractability
        |
        v
ChEMBL target identity verification
        |
        v
Corrected gene–drug interaction analysis
        |
        v
Drug repurposing assessment
        |
        v
Target-to-pathway annotation
        |
        v
Pathway–target–drug integration
        |
        v
Final therapeutic prioritization
        |
        v
Final quality control and evidence traceability
```

## Scripts

| Script | Purpose |
|---|---|
| `01*` | Project 3 target-prioritization preparation, if present |
| `02*` | Target druggability / tractability assessment |
| `03*` | Initial gene–drug interaction analysis |
| `03A*` | ChEMBL target identity verification |
| `03B*` | Corrected ChEMBL drug/compound interaction analysis |
| `04*` | Drug repurposing and pharmacological evidence assessment |
| `05*` | Initial pathway–target–drug integration |
| `05A*` | Target-to-pathway annotation using g:Profiler |
| `05B*` | Corrected pathway–target–drug integration |
| `06*` | Final therapeutic target and drug candidate prioritization |
| `07*` | Final quality control and evidence traceability |

The exact filenames are preserved from the working Project 3 directory.

## Final Project 3 results

| Rank | Target | Final score | Class |
|---:|---|---:|---|
| 1 | MMP1 | 0.883673 | Final therapeutic candidate |
| 2 | PLAU | 0.793965 | Final therapeutic candidate |
| 3 | LOXL2 | 0.793843 | Final therapeutic candidate |
| 4 | SERPINE1 | 0.643750 | High-priority target |
| 5 | INHBA | 0.544103 | Pathway-supported target |
| 6 | COL4A1 | 0.541388 | Pathway-supported target |
| 7 | COL4A2 | 0.524122 | Pathway-supported target |
| 8 | COL11A1 | 0.523296 | Pathway-supported target |
| 9 | LAMC2 | 0.492226 | Pathway-supported target |
| 10 | PLAUR | 0.468503 | Pathway-supported target |

## Quality-control status

The final QC stage passed the core checks:

- 10 priority targets analyzed
- 10 targets have final rankings
- 10 targets have pathway evidence
- 3 targets have direct drug evidence
- 3 targets have pathway + direct drug evidence
- 3 targets have repurposing support
- 0 duplicate target genes
- 0 drug-evidence consistency failures
- 0 repurposing-evidence consistency failures
- Expected final candidates MMP1, PLAU, and LOXL2 are present

## Important methodological note

Project 3 uses evidence from several external resources and a project-specific
scoring framework. A high Project 3 score means that a target has strong
support **within this analysis pipeline**; it does not by itself establish
clinical efficacy or prove that a drug is suitable for a particular disease.

The ChEMBL mapping correction is important. Generic protein-complex matches
such as collagen and laminin were excluded from direct gene-specific drug
attribution when the target could not be resolved to the individual gene
product.

## Reproducibility

The repository contains the analysis scripts and selected result tables
needed to inspect the workflow. Private Windows paths, Python caches,
Git metadata, and transient raw API response dumps are intentionally excluded
from the GitHub package.

For a reproducible run, install the dependencies used by the scripts and
execute the scripts in numerical order.

## Suggested repository structure

```text
Project_3_GitHub/
├── README.md
├── LICENSE
├── .gitignore
├── requirements.txt
├── Scripts/
├── Results/
├── Data/
└── docs/
```
