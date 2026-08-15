#!/usr/bin/env python3
"""
Project 3 — GitHub-ready packaging script

Run from anywhere:
    python github_ready_script.py

The script discovers the Project 3 folder from this file's location (or the
current working directory), creates a clean GitHub-ready copy, excludes
private/local/generated clutter, writes documentation, and creates a ZIP
archive ready for upload.

It does NOT modify or delete the original Project 3 files.
"""

from pathlib import Path
import shutil
import zipfile
import hashlib
from datetime import datetime

PROJECT_NAME = "Project 3"
OUTPUT_NAME = "Project_3_GitHub"
ZIP_NAME = "Project_3_GitHub.zip"

# Files/folders that should never be uploaded.
EXCLUDED_DIRS = {
    ".git",
    ".github",
    "__pycache__",
    ".venv",
    "venv",
    "env",
    ".idea",
    ".vscode",
    "node_modules",
}

EXCLUDED_FILE_NAMES = {
    ".DS_Store",
    "Thumbs.db",
    "desktop.ini",
}

# Private/local path artifacts and large transient API dumps.
EXCLUDED_NAME_PARTS = {
    "raw_responses",
    "api_responses",
}

TEXT_EXTENSIONS = {
    ".py", ".md", ".txt", ".csv", ".tsv", ".json", ".yml", ".yaml",
    ".ini", ".toml", ".sh", ".ps1", ".bat"
}


def find_project_root():
    candidates = [
        Path(__file__).resolve().parent,
        Path.cwd().resolve(),
    ]

    for candidate in candidates:
        if (candidate / "Scripts").is_dir() and (candidate / "Results").is_dir():
            return candidate

        # If this script is placed inside Project 3/GitHub, use its parent.
        if candidate.name.lower() == "github" and (candidate.parent / "Scripts").is_dir():
            return candidate.parent

    raise FileNotFoundError(
        "Could not find Project 3. Put github_ready_script.py inside the "
        "Project 3 folder (recommended) or run it from that folder."
    )


def should_exclude(src: Path, project_root: Path):
    rel = src.relative_to(project_root)

    if any(part in EXCLUDED_DIRS for part in rel.parts):
        return True

    if src.name in EXCLUDED_FILE_NAMES:
        return True

    lower_name = src.name.lower()

    if any(part in lower_name for part in EXCLUDED_NAME_PARTS):
        return True

    # Do not package local Python cache files.
    if src.suffix in {".pyc", ".pyo"}:
        return True

    return False


def copy_project(project_root: Path, output_root: Path):
    copied = []
    skipped = []

    for src in project_root.rglob("*"):
        if src == output_root or output_root in src.parents:
            continue

        if should_exclude(src, project_root):
            skipped.append(src.relative_to(project_root).as_posix())
            continue

        rel = src.relative_to(project_root)
        dst = output_root / rel

        if src.is_dir():
            dst.mkdir(parents=True, exist_ok=True)
            continue

        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst)
        copied.append(rel.as_posix())

    return copied, skipped


def write_github_docs(output_root: Path):
    readme = """# Project 3 — Therapeutic Target and Drug Repurposing Analysis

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
"""

    gitignore = """# Python
__pycache__/
*.py[cod]
*.pyo

# Virtual environments
.venv/
venv/
env/

# IDE
.vscode/
.idea/

# OS
.DS_Store
Thumbs.db
desktop.ini

# Logs
*.log

# Secrets / local configuration
.env
*.env

# API/transient raw dumps
*raw_responses*
*api_responses*

# Local absolute-path exports
*.local.csv
"""

    license_text = """MIT License

Copyright (c) 2026 Project 3 contributors

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files, to deal in the Software
without restriction, including without limitation the rights to use, copy,
modify, merge, publish, distribute, sublicense, and/or sell copies of the
Software, and to permit persons to whom the Software is furnished to do so,
subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
"""

    requirements = """pandas
numpy
requests
matplotlib
seaborn
gprofiler-official
"""

    docs_dir = output_root / "docs"
    docs_dir.mkdir(parents=True, exist_ok=True)

    (output_root / "README.md").write_text(readme, encoding="utf-8")
    (output_root / ".gitignore").write_text(gitignore, encoding="utf-8")
    (output_root / "LICENSE").write_text(license_text, encoding="utf-8")
    (output_root / "requirements.txt").write_text(requirements, encoding="utf-8")

    methodology = """# Project 3 Methodology

Project 3 combines five evidence dimensions:

1. Priority target evidence from the upstream therapeutic-target assessment.
2. Target tractability / druggability evidence.
3. ChEMBL target identity and direct mechanism evidence.
4. Drug repurposing evidence.
5. Pathway annotation and pathway–target–drug integration.

The final prioritization is a project-specific computational ranking. It should
be interpreted as evidence prioritization rather than a clinical recommendation.

The corrected ChEMBL workflow deliberately avoids attributing drugs to a gene
when ChEMBL resolves the search only to a generic protein-complex group.
This prevents generic collagen/laminin evidence from being incorrectly assigned
to individual collagen or laminin genes.
"""
    (docs_dir / "METHODOLOGY.md").write_text(methodology, encoding="utf-8")


def make_manifest(output_root: Path):
    rows = []
    for path in sorted(output_root.rglob("*")):
        if path.is_file():
            rel = path.relative_to(output_root).as_posix()
            digest = hashlib.sha256(path.read_bytes()).hexdigest()
            rows.append(f"{digest}  {rel}")

    (output_root / "SHA256SUMS.txt").write_text(
        "\n".join(rows) + "\n", encoding="utf-8"
    )


def make_zip(output_root: Path, zip_path: Path):
    if zip_path.exists():
        zip_path.unlink()

    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for path in sorted(output_root.rglob("*")):
            if path.is_file():
                arcname = Path(output_root.name) / path.relative_to(output_root)
                zf.write(path, arcname.as_posix())


def main():
    project_root = find_project_root()
    parent = project_root.parent

    output_root = parent / OUTPUT_NAME
    zip_path = parent / ZIP_NAME

    if output_root.exists():
        shutil.rmtree(output_root)

    output_root.mkdir(parents=True, exist_ok=True)

    print("=" * 70)
    print("PROJECT 3 — GITHUB READY PACKAGING")
    print("=" * 70)
    print(f"Source: {project_root}")
    print(f"Output: {output_root}")

    copied, skipped = copy_project(project_root, output_root)
    write_github_docs(output_root)
    make_manifest(output_root)
    make_zip(output_root, zip_path)

    print("\nPackaging complete.")
    print(f"Files copied: {len(copied)}")
    print(f"Files skipped: {len(skipped)}")
    print(f"GitHub folder: {output_root}")
    print(f"ZIP archive:   {zip_path}")
    print("\nRecommended next step:")
    print("1. Open the GitHub-ready folder.")
    print("2. Review README.md and requirements.txt.")
    print("3. Create a GitHub repository.")
    print("4. Upload the contents of the GitHub-ready folder.")
    print("=" * 70)


if __name__ == "__main__":
    main()
