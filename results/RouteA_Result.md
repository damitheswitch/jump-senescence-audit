# Route A result: falsified

*1 December 2026, lead review of results/routeA/routeA_report.md. Preregistration 06 (sha256 cc4a9efb...), fixed before scoring. No em-dashes by design.*

| Test | Number | Rule | Verdict |
|---|---|---|---|
| HA1: CellAge Induces vs other non-excluded active ORF genes, arrest-state score | AUC 0.549 (95% CI 0.442 to 0.650), p 0.195 | p at most 0.025 | FAIL |
| HA1b: AUC Induces minus AUC Inhibits | -0.028, p 0.63 | p at most 0.05 | FAIL |
| HA1c: Induces in top 5% | 1 of 32, OR 0.72 | none | ungraded |
| HA2: held-out CDK inhibitor compounds vs activity-matched compounds | AUC 0.514 (0.399 to 0.626) | at least 0.65 | FAIL |
| HA3: CRISPR, CellAge Inhibits | AUC 0.368 (0.260 to 0.469) | none | ungraded |

**What it means (INFERENCE).** Scoring by shape removed the death-gene artefact. But the CDK-inhibitor arrest shape does not pick out known senescence genes, and it does not transfer to CDK-inhibitor drugs. The interval for HA1 still allows a modest effect (AUC up to 0.65), with only 27 Induces genes. JUMP's 48 h ORF assay therefore gives no usable senescence signal by either scoring rule.

**Two limits of the test itself, to keep in view:**
- CellAge "Induces" is a mixed label. It includes oncogene-induced senescence genes, whose overexpression in a cancer line can drive growth, not arrest.
- In CRISPR, the old projection axis and count-only rank Inhibits above chance (AUC 0.70 and 0.65), while the shape score does not. This fits essentiality, not arrest shape.

**Deviation note.** After plate-only re-centring, CRISPR has 223 non-excluded active genes, not the 329 written in 06 (a count error in the preregistration text). HA3 is ungraded, so no verdict changes.

**Decision.** The JUMP line is closed: two preregistered negatives. Route B (PERISCOPE, about 1 to 2 weeks after knockout, A549 p53 wild type versus HeLa p53 degraded) is the remaining route that addresses the timing problem.
