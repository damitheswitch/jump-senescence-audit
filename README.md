# JUMP Senescence Morphology Audit

Preregistered, blinded evaluation of whether public genome-scale Cell Painting atlases ([JUMP cpg0016](https://doi.org/10.1038/s41592-025-02753-9) and [PERISCOPE](https://pubmed.ncbi.nlm.nih.gov/39870862/)) can rank genetic regulators of senescence-like arrest morphology (SLAM).

**Short answer:** No. Across three preregistered evaluations, neither a compound-trained linear axis nor an orthogonalized `CDKN1A`/`CDKN1B` arrest-direction cosine score recovers known senescence regulators in 48 to 96 h JUMP profiles, and a longer-timepoint (1 to 2 week) p53-arrest feasibility gate in PERISCOPE returns NO-GO.

## Summary of Evaluations

### 1. Study 1: Compound-Trained Linear Axis (JUMP cpg0016, U-2 OS)
An L2-regularized logistic regression axis trained on 13 senescence-inducing drugs (8 DNA-damaging agents, 3 CDK4/6 inhibitors, 2 MDM2 inhibitors) passed all compound-side feasibility gates (12/13 held-out inducers above the 95th percentile of plate-matched DMSO; leave-one-class-out AUC 0.897 to 0.981; activity-matched non-inducer AUC 0.659). When applied blindly to 12,597 ORF genes (48 h) and 7,975 CRISPR knockouts (96 h), all three preregistered falsifiers were triggered:

| Test | Pass Rule | Primary Axis | S1 (No Count Proxies) | Count Only | Verdict |
|---|---|---|---|---|---|
| H1: Held-out ORFs (`CDKN1A`, `CDKN1B`, `CDKN2A`, `TP53`) in top 5% | >= 3 of 4 | 0 / 4 | 0 / 4 | 1 / 4 | FAIL |
| H2 ORF: CellAge Induces OR (95% CI) | CI > 1 | 1.07 (0.57 to 1.84) | 1.15 (0.63 to 1.95) | 0.59 (0.25 to 1.19) | FAIL |
| H2 CRISPR: CellAge Inhibits OR (95% CI) | Descriptive | 2.57 (1.76 to 3.66) | 2.33 | 3.71 (2.66 to 5.10) | Essentiality-driven |
| H3 ORF: log OR (axis minus count) | CI > 0 | +0.57 (-0.20 to 1.53) | +0.64 | - | FAIL |
| H3 CRISPR: log OR (axis minus count) | CI > 0 | -0.36 (-0.71 to -0.05) | -0.46 | - | FAIL |

Top-scoring ORFs were extrinsic apoptosis genes (`FADD`, `FASLG`, `CASP8`, `TNFRSF10B`), and top CRISPR hits were essential fitness genes (`NXF1`, `KIF23`, `RRM2`, `RPA1`, `POLR2A`).

### 2. Study 2 (Route A): Orthogonalized Arrest-Direction Cosine Score (`a*`)
Post-unblinding diagnostics showed that `CDKN1A` and `CDKN1B` ORFs share a reproducible non-apoptotic morphological direction (pairwise cosines 0.683 to 0.873), whereas apoptosis ORFs dominate linear dot-product projection through larger profile norms. We preregistered a direction-only cosine score (`a*`) orthogonalized to both apoptosis and cell-count directions, excluding all 113 previously inspected genes:

| Hypothesis | Test Set | Observed Metric (95% CI) | p-value | Rule | Verdict |
|---|---|---|---|---|---|
| HA1 (primary) | 638 active ORFs (27 Induces) | AUC 0.549 (0.442 to 0.650) | 0.1946 | p <= 0.025 | FAIL |
| HA1b (signed) | Induces (27) minus Inhibits (28) | diff -0.028 (-0.175 to 0.131) | 0.6265 | p <= 0.05 | FAIL |
| HA2 (compounds) | 34 held-out CDK inhibitors vs 340 matched | AUC 0.514 (0.399 to 0.626) | - | AUC >= 0.65 | FAIL |
| HA3 (CRISPR) | 223 active KOs (29 Inhibits) | AUC 0.368 (0.260 to 0.469) | 0.9892 | Descriptive | Null |

### 3. Study 3 (Route B): PERISCOPE Feasibility Gate (A549 vs HeLa)
To test whether a 1 to 2 week CRISPR knockout assay recovers p53-mediated arrest morphology, we evaluated `MDM2`, `PPM1D`, and `USP7` knockouts in A549 (TP53 wild-type) versus HeLa (TP53-degraded). The gate returned **NO-GO**: `MDM2` did not clear the activity threshold in A549 (mAP = 0.037, p = 0.092), `PPM1D` was inactive (p = 0.354), and `MDM2` did not align with active `USP7` (cosine 0.058 vs threshold 0.30).

## Key Takeaways

1. **Norm dominance by cell death:** Compound-trained linear projections reward extreme perturbation norms (apoptosis) over moderate-norm arrest shapes.
2. **Essentiality confounding:** In JUMP CRISPR, CellAge `Inhibits` enrichment on the drug axis (OR = 2.57) is weaker than a pure low-cell-count ranking (OR = 3.71).
3. **Feature pruning in public releases:** The 614-feature `all_v1.0b_featselect` JUMP table omits raw cell/nuclear `Area`, `FormFactor`, and integrated nuclear DNA intensity.
4. **Assay duration:** 48 h in a `CDKN2A`-silenced osteosarcoma line (U-2 OS) captures acute CDK-inhibitor arrest rather than mature senescence.

## Repository Structure

```text
code/              Analysis scripts (gate, main, diagnostics, routeA, routeB_gate, unit tests)
preregistrations/  Frozen preregistration plans for Studies 1, 2, and 3
results/           Verified summary reports, test tables, and SHA-256 provenance records
```

## Data Sources

Large input profile matrices are not stored in this repository and can be downloaded from their original public releases:
- JUMP cpg0016 `ALL/v1.0b` feature-selected profiles (`profiles_wellpos_cc_var_mad_outlier_featselect.parquet`, 614 features) and well cell counts: Chandrasekaran et al. (2025), *Nature Methods*.
- Drug Repurposing Hub compound annotations and CellAge Build 3 (`Induces`/`Inhibits` gene lists).
- PERISCOPE guide-level merged profiles (A549 and HeLa DMEM): Ramezani et al. (2025), *Nature Methods*.

## License

MIT
