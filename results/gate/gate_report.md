# SLAM feasibility gate report

Decision: **GO**

Computed by `code/gate.py` per `03_Preregistration.md`. Compound and control wells only; no ORF or CRISPR gene reagent was loaded or scored (see Blinding).

## Gate results

| Test | Number | Threshold | Result |
|---|---|---|---|
| G1a leave-one-compound-out | 12 of 13 inducers above plate-matched DMSO 95th percentile | at least 9 of 13 | PASS |
| G1b held-out class DNA_damage | AUC 0.897 | at least 0.75 | PASS |
| G1b held-out class CDK4/6 | AUC 0.981 | at least 0.75 | PASS |
| G1b held-out class MDM2 | AUC 0.943 | at least 0.75 | PASS |
| G2 inducers vs activity-matched non-inducers | AUC 0.659 (bootstrap 95% interval 0.506 to 0.798) | at least 0.65 | PASS |
| G3 compound vs ORF plates (poscons) | Spearman rho 1.000 (n = 4 compounds) | at least 0.7 | PASS |
| G3 compound vs CRISPR plates (poscons) | Spearman rho 0.857 (n = 8 compounds) | at least 0.7 | PASS |
| G4 (report only) count-only AUC | 0.803 (plate-recentred log count); 0.773 (raw log count) | none | report |
| G4 (report only) partial correlation axis vs log count | -0.371 (given inducer/DMSO label) | none | report |

G1 = PASS (G1a PASS, G1b PASS); G2 = PASS; G3 = PASS.

## Decision label: GO

Rule: G1a, G1b, G2, G3 all pass gives GO; G1 and G3 pass with G2 failing gives CONDITIONAL; G1 or G3 failing gives NO-GO.

## Important caveat for G3

Only 4 of the 8 compound positive controls (AMG900, LY2109761, quinidine, TC-S-7004) have wells on ORF plates (AMG900: 205, dexamethasone: 0, FK-866: 0, LY2109761: 205, NVS-PAK1-1: 0, quinidine: 205, TC-S-7004: 205, aloxistatin: 0 wells). The ORF Spearman is therefore on n = 4 compounds, where rho can take only a few coarse values. All 8 are on CRISPR plates (n = 8). Per the preregistered rule the number is compared with 0.7 as it stands; the lead should weigh the n = 4 limitation.

## G1a per-compound leave-one-compound-out

| cls | compound | n_wells | n_plates | n_train_neg | n_ref_dmso | C | inner_cv_auc | median_well_score | p95_ref | frac_wells_above_p95 | well_vs_ref_auc | pass_g1a |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| DNA_damage | etoposide | 5 | 5 | 1050 | 80 | 0.100 | 0.966 | 8.489 | 1.547 | 1.000 | 1.000 | True |
| DNA_damage | doxorubicin | 15 | 10 | 1000 | 190 | 0.100 | 0.965 | 3.345 | 2.052 | 0.667 | 0.883 | True |
| DNA_damage | 10-hydroxycamptothecin | 10 | 10 | 1030 | 335 | 0.100 | 0.970 | 7.054 | 2.087 | 1.000 | 0.999 | True |
| DNA_damage | 9-aminocamptothecin | 3 | 3 | 1100 | 96 | 0.010 | 0.975 | 5.673 | 1.438 | 0.667 | 0.667 | True |
| DNA_damage | bleomycin | 12 | 12 | 980 | 254 | 0.100 | 0.966 | 6.295 | 1.738 | 1.000 | 0.999 | True |
| DNA_damage | cisplatin | 5 | 5 | 1080 | 170 | 0.100 | 0.970 | 2.839 | 2.188 | 0.600 | 0.942 | True |
| DNA_damage | mitomycin C | 5 | 5 | 1080 | 115 | 0.100 | 0.969 | 7.891 | 1.630 | 1.000 | 1.000 | True |
| DNA_damage | hydroxyurea | 15 | 15 | 980 | 480 | 0.100 | 0.971 | 1.183 | 1.654 | 0.333 | 0.869 | False |
| CDK4/6 | palbociclib | 10 | 5 | 1030 | 190 | 0.100 | 0.967 | 3.979 | 3.424 | 0.700 | 0.961 | True |
| CDK4/6 | abemaciclib | 10 | 10 | 1010 | 250 | 0.100 | 0.964 | 3.927 | 2.374 | 0.900 | 0.978 | True |
| CDK4/6 | ribociclib | 5 | 5 | 1060 | 80 | 1.000 | 0.961 | 5.854 | 1.713 | 1.000 | 0.988 | True |
| MDM2 | nutlin-3 | 19 | 17 | 910 | 419 | 1.000 | 0.985 | 3.260 | 2.055 | 0.789 | 0.916 | True |
| MDM2 | idasanutlin | 8 | 8 | 1030 | 176 | 1.000 | 0.970 | 3.521 | 1.888 | 0.750 | 0.945 | True |

## G1b leave-one-class-out

| held_out_class | n_test_wells | n_ref_dmso | n_train_pos | n_train_neg | C | inner_cv_auc | auc | pass_g1b |
|---|---|---|---|---|---|---|---|---|
| DNA_damage | 70 | 1530 | 52 | 520 | 0.001 | 0.957 | 0.897 | True |
| CDK4/6 | 25 | 470 | 97 | 880 | 0.100 | 0.964 | 0.981 | True |
| MDM2 | 27 | 595 | 95 | 810 | 0.100 | 0.981 | 0.943 | True |

## Sensitivity: literal DMSO sampling (no reserved reference)

Main results reserve half of the DMSO wells on each held-out compound's or class's plates so that a held-out reference always exists (many inducers share plates, and the literal 10-per-positive-well draw can use up every DMSO well; see Implementation choices). Literal sampling, with an empty reference counted as a fail:

G1a literal: 11 of 13 pass.

| compound | n_ref_dmso | median_well_score | p95_ref | pass_g1a_literal |
|---|---|---|---|---|
| etoposide | 0 | 8.127 | NA | False |
| doxorubicin | 120 | 4.544 | 1.848 | True |
| 10-hydroxycamptothecin | 335 | 7.054 | 2.087 | True |
| 9-aminocamptothecin | 96 | 5.673 | 1.438 | True |
| bleomycin | 174 | 6.319 | 1.841 | True |
| cisplatin | 170 | 2.839 | 2.188 | True |
| mitomycin C | 115 | 9.465 | 2.542 | True |
| hydroxyurea | 480 | 1.183 | 1.654 | False |
| palbociclib | 190 | 3.979 | 3.424 | True |
| abemaciclib | 230 | 3.458 | 1.756 | True |
| ribociclib | 60 | 6.561 | 0.965 | True |
| nutlin-3 | 339 | 3.170 | 2.311 | True |
| idasanutlin | 156 | 2.841 | 1.551 | True |

| held_out_class | n_ref_dmso | auc |
|---|---|---|
| DNA_damage | 1530 | 0.901 |
| CDK4/6 | 470 | 0.980 |
| MDM2 | 495 | 0.940 |

## G2 matched set summary

Pool of eligible non-inducers: 4148 compounds (at least 3 wells, Drug Repurposing Hub mechanism annotation, not among the 13 positives or 3 mitotic comparators). Matched: 130 (10 per inducer, no replacement). Median absolute activity difference between an inducer and its matches: 0.365; maximum 9.426. Pairwise AUC (each inducer only against its own 10 matches, same model): 0.654. Pool members that also appear in the senescence_inducer_hits file: 32. Full list with activity and scores: `g2_matched_set.tsv`.

| inducer | activity | score |
|---|---|---|
| etoposide | 249.160 | 8.489 |
| doxorubicin | 226.560 | 3.345 |
| 10-hydroxycamptothecin | 276.390 | 7.054 |
| 9-aminocamptothecin | 359.030 | 5.673 |
| bleomycin | 112.760 | 6.295 |
| cisplatin | 68.000 | 2.839 |
| mitomycin C | 158.070 | 7.891 |
| hydroxyurea | 58.510 | 1.183 |
| palbociclib | 135.170 | 3.979 |
| abemaciclib | 147.740 | 3.927 |
| ribociclib | 116.440 | 5.854 |
| nutlin-3 | 75.560 | 3.260 |
| idasanutlin | 115.680 | 3.521 |

## G3 positive-control table (final axis trained on all 13)

| poscon | jcp | score_COMPOUND | n_wells_COMPOUND | score_ORF | n_wells_ORF | score_CRISPR | n_wells_CRISPR |
|---|---|---|---|---|---|---|---|
| AMG900 | JCP2022_037716 | 7.787 | 7620 | 11.367 | 205 | 13.558 | 564 |
| dexamethasone | JCP2022_025848 | -0.169 | 7611 | NA | 0 | -0.751 | 564 |
| FK-866 | JCP2022_046054 | 2.603 | 7607 | NA | 0 | 5.481 | 564 |
| LY2109761 | JCP2022_035095 | 0.736 | 6033 | 3.626 | 205 | -1.771 | 564 |
| NVS-PAK1-1 | JCP2022_064022 | 2.577 | 7614 | NA | 0 | 3.703 | 563 |
| quinidine | JCP2022_050797 | -0.012 | 7613 | -0.612 | 205 | -0.322 | 563 |
| TC-S-7004 | JCP2022_012818 | 5.516 | 7595 | 5.586 | 205 | 6.654 | 563 |
| aloxistatin | JCP2022_085227 | -0.116 | 7192 | NA | 0 | -0.690 | 563 |

## G4 (report only)

- n_wells: 2957
- n_pos: 122
- axis_loco_pooled_auc: 0.9386
- count_only_auc_recentred: 0.8029
- count_only_auc_raw_logcount: 0.7726
- pearson_axis_vs_lcz: -0.5496
- spearman_axis_vs_lcz: -0.2979
- partial_corr_axis_lcz_given_label: -0.3715
- mean_lcz_inducers: -9.7829
- mean_lcz_dmso: -0.0978

Definitions: held-out wells are the LOCO held-out inducer wells and their plate-matched DMSO reference wells pooled over the 13 folds; log count is re-centred per plate on DMSO (lcz). Count-only classifier is a 1-feature logistic regression trained in the same fold on the same training wells. Partial correlation regresses both axis score and lcz on the inducer/DMSO label.

## Comparison class (mitotic, never trained), scored with the final axis

| compound | jcp | subset | n_wells | n_ref_dmso | median_score | p95_ref | frac_above_p95 |
|---|---|---|---|---|---|---|---|
| volasertib | JCP2022_086230 | all_wells | 8 | 206 | 7.237 | 2.370 | 0.875 |
| volasertib | JCP2022_086230 | COMPOUND_plates | 8 | 206 | 7.237 | 2.370 | 0.875 |
| barasertib-HQPA | JCP2022_076804 | all_wells | 5 | 0 | 9.402 | NA | 0.000 |
| barasertib-HQPA | JCP2022_076804 | COMPOUND_plates | 5 | 0 | 9.402 | NA | 0.000 |
| BI-2536 | JCP2022_105442 | all_wells | 302 | 9541 | 1.742 | 1.838 | 0.500 |
| BI-2536 | JCP2022_105442 | COMPOUND_plates | 10 | 140 | 1.242 | 1.460 | 0.500 |

## Sanity facts

- Positive wells used: 122 on 75 plates in total; per inducer below. Inducers dropped: none.
- Plate-matched DMSO negatives in the final (all-13) fit: 1130 wells (up to 10 per positive well, distinct wells within a plate, so plates with several positive wells are capped by the plate's DMSO wells).
- DMSO wells loaded: 93962.

| compound | jcp | cls | wells | plates | sources | own_plate_matched_dmso | dmso_wells_on_plates |
|---|---|---|---|---|---|---|---|
| etoposide | JCP2022_094347 | DNA_damage | 5 | 5 | source_7 | 50 | 160 |
| doxorubicin | JCP2022_063287 | DNA_damage | 15 | 10 | source_7 | 150 | 320 |
| 10-hydroxycamptothecin | JCP2022_028998 | DNA_damage | 10 | 10 | source_7 | 100 | 335 |
| 9-aminocamptothecin | JCP2022_023138 | DNA_damage | 3 | 3 | source_2,source_6,source_8 | 30 | 96 |
| bleomycin | JCP2022_067004 | DNA_damage | 12 | 12 | source_2,source_6,source_7 | 120 | 384 |
| cisplatin | JCP2022_073374 | DNA_damage | 5 | 5 | source_7 | 50 | 170 |
| mitomycin C | JCP2022_019140 | DNA_damage | 5 | 5 | source_7 | 50 | 165 |
| hydroxyurea | JCP2022_095995 | DNA_damage | 15 | 15 | source_2,source_6,source_7,source_8 | 150 | 480 |
| palbociclib | JCP2022_001418 | CDK4/6 | 10 | 5 | source_7 | 100 | 190 |
| abemaciclib | JCP2022_092591 | CDK4/6 | 10 | 10 | source_7 | 100 | 330 |
| ribociclib | JCP2022_078507 | CDK4/6 | 5 | 5 | source_7 | 50 | 160 |
| nutlin-3 | JCP2022_005677 | MDM2 | 19 | 17 | source_2,source_6,source_7,source_8 | 190 | 549 |
| idasanutlin | JCP2022_087049 | MDM2 | 8 | 8 | source_2,source_6,source_7,source_8 | 80 | 256 |

## Blinding

Rows loaded from ORF and CRISPR plates were restricted by perturbation id to the negative controls (ORF: JCP2022_915128 to 915131; CRISPR: JCP2022_800001, 800002) and the 8 compound positive controls; this was asserted in code before any feature was read. No gene reagent score was computed.

| Metadata_PlateType | Metadata_JCP2022 | wells |
|---|---|---|
| CRISPR | JCP2022_012818 | 563 |
| CRISPR | JCP2022_025848 | 564 |
| CRISPR | JCP2022_035095 | 564 |
| CRISPR | JCP2022_037716 | 564 |
| CRISPR | JCP2022_046054 | 564 |
| CRISPR | JCP2022_050797 | 563 |
| CRISPR | JCP2022_064022 | 563 |
| CRISPR | JCP2022_085227 | 563 |
| CRISPR | JCP2022_800001 | 4724 |
| CRISPR | JCP2022_800002 | 2754 |
| ORF | JCP2022_012818 | 205 |
| ORF | JCP2022_035095 | 205 |
| ORF | JCP2022_037716 | 205 |
| ORF | JCP2022_050797 | 205 |
| ORF | JCP2022_915128 | 920 |
| ORF | JCP2022_915129 | 920 |
| ORF | JCP2022_915130 | 920 |
| ORF | JCP2022_915131 | 920 |

## Implementation choices

- Plate key is source plus plate id. Re-centring uses all negative-control wells of the plate (including those that were training negatives), as in the preregistration; only the G1 reference excludes training negatives.
- Reference reservation (deviation from the literal reading, flagged): in every LOCO and class-out fold, half (rounded up) of the DMSO wells of each held-out plate, taken from the seeded permutation, are never drawn as training negatives; the G1 reference is then all DMSO wells on the held-out plates that were not training negatives (so always at least that reserved half). Without it etoposide had zero reference wells because its plate-mates exhaust the plate's DMSO. The literal version is reported as a sensitivity. The final all-13 axis uses no reservation.
- DMSO negatives: for each plate with k training positive wells, the first min(10k, number of DMSO wells) of one seeded (20261201) random permutation of that plate's DMSO wells; so negatives are distinct within a plate.
- G1 reference for a held-out compound or class: DMSO wells on its plates that were not training negatives in that fold, pooled over its plates; 95th percentile by numpy linear interpolation; pass is strict greater-than.
- Inner CV: GroupKFold(5) by plate on training rows, AUC, ties go to the smaller C, refit on all training rows; repeated inside every fold.
- G1b AUC pools all held-out class wells against pooled reference DMSO wells of the class plates.
- G2 activity: Euclidean distance in the 614-feature file space of each COMPOUND or TARGET2 well from the mean of DMSO wells on its plate; compound activity is the median over its wells. Matching is greedy in a seeded random inducer order, nearest 10 by absolute activity difference, without replacement across inducers. Mechanism annotation = non-empty moa through exact InChIKey match to the Drug Repurposing Hub file. Each inducer's score is its LOCO perturbation score; each matched non-inducer is scored with the same fold model as its inducer. Reported AUC pools 13 inducers against 130 matched compounds; the within-match pairwise AUC is secondary.
- G3: poscon score per plate type is the median over that plate type's per-plate re-centred wells; Spearman over compounds present on both plate types (ORF n=4, CRISPR n=8). Compound plates means plate type COMPOUND.
- G4: definitions as stated above (the preregistration says only report).
