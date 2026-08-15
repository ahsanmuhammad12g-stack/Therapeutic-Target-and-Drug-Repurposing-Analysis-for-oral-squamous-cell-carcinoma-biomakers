# Project 3 — Final Therapeutic Target Prioritization

## Research title

**Therapeutic Target Prioritization and Drug Repurposing Analysis of Validated OSCC Biomarkers**

## Status

**COMPLETE — final quality-control package passed.**

---

## Final therapeutic candidates

1. **MMP1**
2. **PLAU**
3. **LOXL2**

---

## Final ranking

| Rank | Target | Final integrated evidence score | Classification |
|---:|---|---:|---|
| 1 | **MMP1** | 0.883673 | FINAL_THERAPEUTIC_CANDIDATE |
| 2 | **PLAU** | 0.793965 | FINAL_THERAPEUTIC_CANDIDATE |
| 3 | **LOXL2** | 0.793843 | FINAL_THERAPEUTIC_CANDIDATE |
| 4 | **SERPINE1** | 0.643750 | HIGH_PRIORITY_TARGET |
| 5 | **INHBA** | 0.544103 | PATHWAY_SUPPORTED_TARGET |
| 6 | **COL4A1** | 0.541388 | PATHWAY_SUPPORTED_TARGET |
| 7 | **COL4A2** | 0.524122 | PATHWAY_SUPPORTED_TARGET |
| 8 | **COL11A1** | 0.523296 | PATHWAY_SUPPORTED_TARGET |
| 9 | **LAMC2** | 0.492226 | PATHWAY_SUPPORTED_TARGET |
| 10 | **PLAUR** | 0.468503 | PATHWAY_SUPPORTED_TARGET |


---

## Main conclusion

The Project 3 pipeline identifies **MMP1, PLAU, and LOXL2** as the
three strongest computationally prioritized therapeutic/drug-repurposing
candidates.

**MMP1** is the strongest overall candidate.

**PLAU** and **LOXL2** form the next tier and have closely similar
final integrated evidence scores.

**SERPINE1** is the strongest secondary target because it retains a
high biological/pathway priority despite lacking sufficient direct
drug evidence to enter the final candidate class.

---

## Evidence integration

The Project 3 workflow integrates:

1. Project 2 validated biomarkers
2. Therapeutic target assessment
3. Network/PPI evidence
4. Target tractability
5. ChEMBL target verification
6. Gene-target/drug interaction evidence
7. Pharmacological evidence
8. Drug repurposing evidence
9. Target-pathway annotation
10. Pathway-target-drug integration
11. Final therapeutic prioritization
12. Quality control and evidence traceability

---

## Final evidence hierarchy

**MMP1 > PLAU ≈ LOXL2 > SERPINE1 > INHBA > COL4A1 > COL4A2 > COL11A1 > LAMC2 > PLAUR**

---

## Scientific interpretation

The three final candidates have convergent computational support from
target prioritization and direct pharmacological evidence.

The final ranking should therefore be interpreted as a **hypothesis
generation framework** for therapeutic investigation.

It does not demonstrate clinical efficacy.

---

## Important limitation

The analysis does not establish:

- clinical efficacy
- safety
- toxicity
- dose
- pharmacokinetics
- pharmacodynamics
- patient benefit
- tumor response
- treatment resistance

Drug-target association alone does not prove that a drug will be
effective against OSCC.

Pathway association alone does not prove therapeutic relevance.

---

## Recommended experimental progression

### Stage 1 — Molecular validation

Validate expression and localization of the prioritized targets in
appropriate OSCC samples or models.

### Stage 2 — Functional validation

Perturb MMP1, PLAU, and LOXL2 individually and determine effects on
relevant malignant phenotypes.

### Stage 3 — Pharmacological validation

Evaluate relevant compounds/inhibitors using concentration-response
experiments.

### Stage 4 — Mechanistic validation

Determine whether pharmacological effects occur through the predicted
target and pathway mechanisms.

### Stage 5 — Preclinical validation

Prioritize candidates for appropriate cellular and preclinical models.

### Stage 6 — Clinical translation

Only candidates supported by sufficient preclinical evidence should
progress toward clinical investigation.

---

## Final Project 3 conclusion

Project 3 is computationally complete.

### Primary therapeutic candidates

**MMP1**

**PLAU**

**LOXL2**

### Secondary high-priority target

**SERPINE1**

These targets should be carried forward as experimentally testable
therapeutic hypotheses rather than as established treatments.

---

## QC status

Script 07 confirmed:

- 10 priority targets
- 10 final rankings
- 10 pathway-supported targets
- 3 direct drug-supported targets
- 3 pathway + drug targets
- 3 repurposing-supported targets
- 3 final therapeutic candidates
- 0 duplicate target genes
- consistent drug evidence
- consistent repurposing evidence

**FINAL STATUS: PROJECT 3 COMPLETE**