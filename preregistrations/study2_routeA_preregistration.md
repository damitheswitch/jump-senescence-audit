# Preregistration, Route A: direction-based arrest-state map in JUMP

*Drafted 1 December 2026 by the Opus lead. Status: FIXED (see section 6). It becomes fixed when the frozen exclusion list and the frozen reference directions are hashed in section 6, before any new score is computed for a non-excluded gene. No em-dashes by design.*

Reasoning: `05_Redemption_Routes.md` (Route A). The earlier preregistration (`03_Preregistration.md`) and its negative result stay unchanged.

## 1. Disclosure of prior looks

- The ORF CellAge Induces enrichment was already tested once (H2 in 03) and failed with a projection score. This is a second attempt at the same biological question with a different score. To pay for two attempts, the significance level is halved: one-sided alpha 0.025.
- Exploratory diagnostics (results/diagnostics/) have already looked at specific genes. Every gene that has been seen is excluded from all held-out tests (section 3).

## 2. Data and preprocessing

- Profiles: the same ALL/v1.0b featselect file (sha256 b46fe912...c965c), with the 4 object-count proxy features removed (610 features).
- ORF plates: the layout-specific well-position correction in `code/diagnostics.py` (lines 150 to 170). For each feature, subtract the median of the wells at the same well position and batch that belong to other replicate-plate sets. Then re-centre per plate on negative controls (median, MAD x 1.4826). CRISPR plates: the same procedure if their layout repeats across replicate plates (checked and logged before scoring), otherwise plate re-centring only.
  - Note: the recipe's own "wellpos" step subtracts a per-well mean across all plates. That does not remove effects specific to the ORF layout, which is why this extra step exists.
- Consensus profile per reagent: the feature-wise median of its wells.
- Activity: mAP of replicate retrieval against negative-control wells, compared with the structure-matched pseudo-reagent null in `code/diagnostics.py`. Active means p at most 0.01. Only active reagents are scored.

## 3. Exclusion list (never usable as test genes)

This is the union of: the 4 H1 genes; RB1; every gene named in `results/main/main_report.md` (top 30 lists); every gene in `results/diagnostics/d1_selected_genes.tsv` and `d4_top50_neighbours.tsv`; the 4 apoptosis reference genes. The code builds the list from those files, writes it to `results/routeA/exclusion_list.txt` and hashes it. Excluded genes are removed from both the top set and the background.

## 4. Reference directions (training; these use only excluded genes)

- Arrest direction **a**: unit vector of the mean consensus profile of CDKN1A reagent 1, CDKN1A reagent 2 and CDKN1B.
- Death direction **d**: unit vector of the mean consensus profile of FADD, FASLG, CASP8 and TNFRSF10B.
- Count direction **c**: unit vector of the Spearman correlations, across all active ORF reagents, between each feature and the reagent's log cell-count change.
- Clean arrest direction **a\***: **a** with its projection onto span(**d**, **c**) removed, then renormalised.
- **Arrest-state score** of a reagent: the cosine similarity between its consensus profile and **a\***. Magnitude is deliberately ignored; this is the fix in Route A.

## 5. Hypotheses, rules, falsifiers

- **HA1 (primary, amended before scoring for power).** Among the 638 non-excluded active ORF genes, of which 27 are CellAge Induces (a count from metadata only), the Induces genes have higher arrest-state scores than the rest. Test: one-sided Mann-Whitney at alpha 0.025, with the AUC and a bootstrap 95% interval reported.
  - **Falsified** if p > 0.025.
  - Why it was amended: the top 5% is only 32 genes, with about 1.4 Induces expected by chance, so the original Fisher test had almost no power. A rank test uses all 638 genes.
- **HA1b (secondary).** The AUC for Induces exceeds the AUC for CellAge Inhibits (28 genes), tested by bootstrap over genes, one-sided, alpha 0.05. This is a signed check: inhibitors should not look arrested.
- **HA1c (secondary, the original form).** Fisher test of Induces in the top 5%, with the OR and interval reported. No pass rule, because it is underpowered.
- **Literature-size null.** gene2pubmed is not reachable (proxy 403), so this null is not run. That is logged as a limitation.
- **HA2 (compound transfer).** Annotated CDK inhibitors in the Drug Repurposing Hub (MoA contains "CDK inhibitor", excluding palbociclib, abemaciclib and ribociclib, which trained the old axis) have a higher arrest-state score than active non-CDK compounds matched on activity (10 per CDK inhibitor, seed 20261202). Compound activity is the median, over a compound's wells, of the Euclidean distance from the plate DMSO centroid in the control-re-centred 610-feature space (the gate G2 definition). The pool is annotated non-CDK compounds with at least 3 wells; matching is nearest in activity, without replacement. Rule: AUC at least 0.65, with a bootstrap interval reported.
  - **Falsified** if AUC < 0.65. The compound score uses the same **a\*** on compound-plate profiles after per-plate DMSO re-centring. Compound-plate well-position correction is the recipe's only.
- **HA3 (descriptive).** For CRISPR, the same Mann-Whitney test with CellAge Inhibits (44 of 329 non-excluded active genes) expected to score high. Reported with no pass rule, because essentiality matching is not yet possible.
- **Comparison, always reported.** HA1 repeated with the old projection score (frozen primary axis) on the same non-excluded gene set, and with a count-only ranking.

## 6. Freeze record (filled in before scoring, 1 December 2026)

- exclusion_list.txt sha256 37b8ce9c3e0f6bee5a2dce9e8e9cd0d904e741dcdea78374c7fec6388873e28d (113 genes)
- reference_directions.tsv sha256 12773a9af1a653e5f38adba407866b42dac031c24bfca3a2773055bc980c46db. Here cos(a,d) is 0.006 and cos(a,c) is -0.43, so a* keeps 0.82 of a's norm.
- Phase 1 code: routeA.py sha256 2bd3c8e2...900d8; slam_common.py sha256 4eb25cfd...d1a05. Activity tables are hashed in results/routeA/freeze_record.json.
- Implementation decisions by the lead before scoring:
  - CRISPR layouts do not repeat across replicate plates (90 distinct among 141), so CRISPR gets plate re-centring only, as section 2 says, and no well-position correction.
  - Feature values are clipped at plus or minus 10, as in the diagnostics.
  - Active CRISPR reagents with 2 or 3 wells are kept.
- Status: FIXED.

## 7. What a pass would and would not mean

- A pass supports this claim only: "in U-2 OS at 48 h, genes whose overexpression produces a CDK-inhibitor-like arrest shape are enriched for known senescence inducers". It does not show that they cause senescence.
- Next tests on a pass: concordance in an independent readout (Route C) and a p53-dependence test (Route B), each preregistered separately.
