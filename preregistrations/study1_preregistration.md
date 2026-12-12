# Preregistration: JUMP senescence-like arrest morphology (SLAM)

*Fixed 1 December 2026, before any profile data were loaded. No em-dashes by design.*

Reasoning for every item is in `01_Experiment_Design.md`. This file lists only the fixed choices.

## Data
- Profiles: ALL/v1.0b `profiles_wellpos_cc_var_mad_outlier_featselect.parquet` (614 features). sha256 recorded at download in `results/gate/provenance.txt`.
- Cell counts: `all_cell_counts.csv.gz` from the 2025_Chandrasekaran publication datastore.
- Compound names: Drug Repurposing Hub annotation via InChIKey (`meta/jump_metadata/senescence_inducer_hits.csv`).
- CellAge Build 3 (`meta/cellage_genes.tsv`).

## Axis
- Positives (13): etoposide JCP2022_094347, doxorubicin JCP2022_063287, 10-hydroxycamptothecin JCP2022_028998, 9-aminocamptothecin JCP2022_023138, bleomycin JCP2022_067004, cisplatin JCP2022_073374, mitomycin C JCP2022_019140, hydroxyurea JCP2022_095995, palbociclib JCP2022_001418, abemaciclib JCP2022_092591, ribociclib JCP2022_078507, nutlin-3 JCP2022_005677, idasanutlin JCP2022_087049.
- Classes: DNA damage (first 8), CDK4/6 (next 3), MDM2 (last 2).
- Comparison class, never training: volasertib JCP2022_086230, barasertib-HQPA JCP2022_076804, BI-2536 JCP2022_105442.
- Negatives: DMSO JCP2022_033924 wells from the same plates as positive wells, up to 10 per positive well, random seed 20261201.
- Model: L2 logistic regression, features standardised on training data, C from {0.001, 0.01, 0.1, 1}, chosen by inner 5-fold cross-validation grouped by plate, scoring AUC. Class weights balanced.
- Well score: decision function. Per plate: subtract the median of that plate's negative-control wells, divide by their MAD (scaled by 1.4826). Negative controls: DMSO (compound and TARGET2 plates), JCP2022_915128 to 915131 (ORF plates), JCP2022_800001 and 800002 (CRISPR plates). Perturbation score: median of its well scores.

## Gate (compound and control wells only)
- G1a: leave-one-compound-out; pass if at least 9 of 13 held-out inducers have median well score above the 95th percentile of their plate-matched DMSO well scores (DMSO wells not used in that fold's training).
- G1b: leave-one-class-out AUC (held-out class wells versus their plate-matched held-out DMSO) at least 0.75 for each of the 3 classes.
- G2: AUC at least 0.65 for the 13 inducers (out-of-fold scores) versus activity-matched non-inducers. Activity = median Euclidean distance of a compound's wells from the plate DMSO centroid. Non-inducer pool = compounds with at least 3 wells, a Drug Repurposing Hub mechanism annotation, not in the 13 positives or 3 mitotic comparators. Match: for each inducer, 10 nearest non-inducers in activity, without replacement, seed 20261201.
- G3: Spearman rho at least 0.7 between the scores of the 8 JUMP positive-control compounds (AMG900 JCP2022_037716, dexamethasone JCP2022_025848, FK-866 JCP2022_046054, LY2109761 JCP2022_035095, NVS-PAK1-1 JCP2022_064022, quinidine JCP2022_050797, TC-S-7004 JCP2022_012818, aloxistatin JCP2022_085227) on compound plates and on ORF plates; same for CRISPR plates. Axis for G3 is trained on all 13 inducers.
- G4: report only (count-only AUC; partial correlation of axis with log cell count).
- Decision: G1a, G1b, G2, G3 all pass gives GO. G1 and G3 pass, G2 fails gives CONDITIONAL. G1 or G3 fails gives NO-GO.

## Main analysis (after GO)
- H1: pass if at least 3 of the 4 genes CDKN1A, CDKN2A, CDKN1B, TP53 have an ORF reagent in the top 5% of all ORF reagents (if CDKN1A has two reagents, the better counts as the gene; both ranks are reported).
- H2: one-sided Fisher exact test, top 5% versus rest, CellAge Induces for ORF and Inhibits for CRISPR, the four H1 genes (CDKN1A, CDKN2A, CDKN1B, TP53) removed from both modalities, controls removed, other genes kept; report odds ratio with 95% interval. F2 if the ORF interval includes 1.
- H3: same test with a ranking by low cell count; difference of log odds ratios by 2,000 gene-level bootstrap resamples. F3 if the count ranking is equal or larger (interval of the difference includes or lies below 0).
- ORF split-half replication and the compound map (compounds with at least 3 wells) are descriptive: no pass rule.
- All results reported regardless of outcome.

## Deviations
- 2026-12-01, before any gate output existed: named the 8 G3 positive-control compounds, made the H2 exclusion set explicit, and stated that replication and the compound map are descriptive. Clarifications raised in review, not changes driven by data.
- 2026-12-01, after the gate and before any ORF or CRISPR gene reagent was scored (lead review of results/gate/):
  - Deviation 1 (gate implementation): for G1a/G1b, half of the DMSO wells on held-out plates (rounded up) are reserved and never trained on, because the literal rule left etoposide with no reference wells. The literal version is reported as a sensitivity (G1a 11 of 13); the decision label is GO either way.
  - Frozen primary axis: results/gate/final_axis_coefficients.tsv, sha256 d1b153ef27217b78e85cae501cb3d171463bc0e2d8ea7fbd45bd1ef1862730b0, C = 0.1. Profiles sha256 b46fe912de28128d13c7ab2b2ff68cc0c80fd1b41941a7e7520e51c0ac8f965c.
  - Added sensitivity axis S1 (not a replacement): same procedure with the 4 object-count proxy features removed (Cells_Children_Cytoplasm_Count, Cells_Parent_CellsIncludingEdges, Nuclei_Children_Cytoplasm_Count, Nuclei_Parent_NucleiIncludingEdges). Reason: count-only AUC was 0.80 and a count proxy carries the largest raw-unit weight, so falsifier F3 needs an axis that cannot read count through these features. H1 to H3 are reported for both; the primary axis stays primary.
  - Added sensitivity S2: hand-picked score (Wolff 2025 style), defined before unblinding as z(Cells_AreaShape_Area) minus z(Nuclei_Intensity_IntegratedIntensity_DNA) if both are among the 614 features, otherwise the nearest available area and DNA-intensity features, named in the output before scoring.
  - Interpretation rule added: G2 passed narrowly (AUC 0.659, 95% interval 0.51 to 0.80) and the mitotic inhibitors score high. Any write-up therefore calls the phenotype "arrest morphology shared with senescence inducers" and makes no claim of specificity to senescence over other arrest.
