# EXPLORATORY, post-unblinding: diagnostics D1 to D5 after the preregistered negative result

**EXPLORATORY, post-unblinding.** These are diagnostics to guide the design of a NEW study. They are not findings and test no preregistered hypothesis. All numbers are read from the script output (`code/diagnostics.py`, tables in this folder). The CDKN1A/CDKN1B/TP53/apoptosis genes are already unblinded, so every gene-anchored result here is circular for confirmation purposes.

## Key numbers (all from the tables below)

- D1: CDKN2A mAP percentile 35.7, distance percentile 8.4, p vs structure-matched null 0.668. CDKN1A (two reagents) mAP percentile 98.5, 98.5, distance percentile 99.8, 98.2; CDKN1B 98.5 / 98.3; TP53 30.4 / 8.4; RB1 54.6 / 38.3. Distinguishable from controls: 9.9% above null p95 (5% expected), estimated true fraction 5.2% (mAP) or 10.2% (distance).
- D2: mean of six pairwise cosines among CDKN1A r1, CDKN1A r2, CDKN1B, TP53 = 0.433 vs activity-matched null 0.043 (p 0.0008); the three CDKN1A/CDKN1B profiles are mutually similar (cosines 0.68 to 0.87), TP53 is not similar to any of them (cosines 0.06 to 0.12). Mean arrest profile vs all 13 inducers: cosine 0.425; vs apoptosis ORFs 0.025.
- D3: cosine of the drug axis with the apoptosis-ORF direction 0.112 (cos^2 0.0127), with the low-count direction 0.081 (cos^2 0.0065); inducer class profiles have cosine with the apoptosis direction of DNA_damage 0.007, CDK4/6 -0.073, MDM2 0.148.
- D4: top-50 neighbours of mean(CDKN1A, CDKN1B) contain 3 CellAge Induces genes (6.0% vs 2.1% background; Fisher one-sided p 0.088); random active-gene queries give a mean of 1.79 (fraction of random queries at or above the observed count 0.283). Circular and exploratory.
- D5: no Area or FormFactor feature in the 614; present: Cytoplasm_AreaShape_Perimeter, Nuclei_AreaShape_Perimeter, plus other AreaShape and DNA intensity features (see D5).

## Method summary

- Profile space: the 614 selected features of all_v1.0b_featselect. Per plate and per feature, robust z against that plate's negative controls (ORF negcon reagents JCP2022_915128 to 915131 on ORF plates; DMSO on compound plates), z = (x - median)/(1.4826 MAD), clipped to +-10. Wells: 82,483 on ORF plates (76,053 treatment wells on 15,126 ORF reagents, 3,680 negcon wells), plus the 13 inducer and 3 mitotic comparator compounds and the DMSO wells of their plates (compound plates only, as in the gate). Reagent consensus = median over wells of z. Gene consensus = mean of reagent consensus.
- Precomputed ORF activity: searched the datasets repo (metadata, manifests) and the 552,000-line listing of Cell Painting Gallery `publication_data` (2025_Chandrasekaran, 2026_jump_lite). The only mAP / activity outputs there are for compounds (`.../2025_Chandrasekaran/jump_production_datastore/processed/copairs/runs/activity/compound_*/results/activity_ap_scores.csv`, `activity_map_results.csv`) and compound analyses; no ORF or CRISPR mAP table was found (`orf.parquet`, `orf_cell_counts.csv.gz` and `external/motive/orf/*` are metadata, counts and motive maps only). Listing is a name search, files were not opened; the ORF activity below is therefore computed here, not taken from published tables.
- D1 activity score: mean average precision (cosine similarity, the JUMP/copairs convention) of each ORF reagent's wells (positives = the reagent's other wells, negatives = all ORF negcon wells), computed in this script (no copairs package). Null: structure-matched pseudo-reagents, i.e. the negcon wells of one (replicate plate set, well position, negcon id) group (same layout as a real reagent: replicate wells share one well position on one set of replicate plates), 736 groups, each scored against all other negcon wells; a plain random-negcon null was tried first and is reported for comparison only, because it ignores the shared well position and plate set of replicate wells; negatives for a pseudo-reagent exclude its own negcon id because the four negcon constructs differ from one another (cosine between their medians -0.63 to 0.16) ; p = (1 + #null >= obs)/(1 + n_null); q = Benjamini-Hochberg over all 15,126 reagents. Second score: distance of the consensus z profile from the negcon centroid (Euclidean norm, same permutation nulls).
- Activity-matched null for D2 and D3: for each profile, the 200 ORF reagents nearest in mAP rank (named CDKN, TP53, RB1 and apoptosis reagents excluded).
- Preprocessing added here: a well-position correction on ORF plates (subtract the per-feature median of wells at the same well position and batch from OTHER replicate-plate sets, then re-centre on plate negcon), because all_v1.0b_featselect has none and replicate wells otherwise share a position effect (see the sensitivity section at the end for results without it).
- Caveat: negcon wells are pooled across plates. Plate-level re-centring removes the plate offset, not plate-specific shape. Reagents have 4 to 10 wells (median 5), on distinct plates for most.

## D1. Is CDKN2A ORF phenotypically active?

Of 15,126 ORF reagents: 9.9% have mAP above the 95th percentile of the structure-matched null (5% expected by chance), 5.1% above the 99th percentile (1% expected); Storey-style estimate of the truly distinguishable fraction = 1 - (1 - 0.099)/0.95 = 5.2%. By the distance-from-negcon score 14.7% exceed the null 95th percentile (estimated truly distinguishable 10.2%). Reagents with p <= 0.01 (called active below): 700 (4.6%). BH q < 0.05 gives 0 reagents, but the null has only 736 pseudo-reagents (smallest p = 0.00814), so q is resolution-limited and not used. Median reagent mAP 0.066; structure-matched null mean 0.140, 95th percentile 0.604; plain random-negcon null mean 0.0031, which would call 64.9% of reagents active (p<=0.01) and is rejected because replicate wells share one well position and one plate set. Percentile = percent of all ORF reagents with a lower score (100 = most active).

| gene | jcp | n_wells | mAP | mAP_pctile | p_mAP | q_mAP | dist | dist_pctile | q_dist | count_z |
|---|---|---|---|---|---|---|---|---|---|---|
| CDKN2A | JCP2022_909999 | 5 | 0.028 | 35.720 | 0.668 | 1.000 | 12.988 | 8.376 | 0.737 | 0.347 |
| CDKN1A | JCP2022_900259 | 5 | 1.000 | 98.526 | 0.008 | 0.200 | 81.233 | 99.795 | 0.160 | -4.958 |
| CDKN1A | JCP2022_914383 | 5 | 1.000 | 98.526 | 0.008 | 0.200 | 52.230 | 98.235 | 0.294 | -2.124 |
| CDKN1B | JCP2022_905589 | 5 | 1.000 | 98.526 | 0.008 | 0.200 | 52.897 | 98.314 | 0.294 | -2.566 |
| TP53 | JCP2022_906628 | 5 | 0.020 | 30.385 | 0.719 | 1.000 | 12.987 | 8.356 | 0.737 | -1.586 |
| RB1 | JCP2022_906410 | 5 | 0.080 | 54.648 | 0.459 | 0.981 | 16.145 | 38.318 | 0.514 | 0.617 |
| FADD | JCP2022_901878 | 5 | 1.000 | 98.526 | 0.008 | 0.200 | 124.381 | 99.974 | 0.160 | -11.146 |
| FASLG | JCP2022_900081 | 5 | 0.806 | 93.468 | 0.024 | 0.327 | 63.110 | 99.246 | 0.160 | -3.828 |
| CASP8 | JCP2022_909984 | 5 | 1.000 | 98.526 | 0.008 | 0.200 | 142.586 | 100.000 | 0.160 | -22.664 |
| TNFRSF10B | JCP2022_906827 | 5 | 1.000 | 98.526 | 0.008 | 0.200 | 129.043 | 99.987 | 0.160 | -15.646 |

CDKN2A (JCP2022_909999): mAP 0.028, percentile 35.7, q(mAP) 1; distance percentile 8.4, q 0.737. Nominal p vs the 736-group null: 0.6676.

## D2. Do the canonical arrest ORFs share a morphology?

Arrest set: CDKN1A reagent 1 (JCP2022_900259), CDKN1A reagent 2 (JCP2022_914383), CDKN1B (JCP2022_905589), TP53 (JCP2022_906628). Cosine of consensus z profiles; matched null = random pairs from activity-matched pools (200 reagents each, 20000 draws); unmatched null = random ORF pairs.

| pair | cosine | matched_null_mean | matched_null_sd | matched_null_p95 | p_matched | unmatched_null_mean | p_unmatched |
|---|---|---|---|---|---|---|---|
| CDKN1A_r1 vs CDKN1A_r2 | 0.8727 | 0.0739 | 0.2744 | 0.5471 | 0.0011 | 0.0145 | 0.0001 |
| CDKN1A_r1 vs CDKN1B | 0.6826 | 0.0716 | 0.2716 | 0.5366 | 0.0175 | 0.0147 | 0.0001 |
| CDKN1A_r1 vs TP53 | 0.1221 | 0.0193 | 0.1631 | 0.2875 | 0.2628 | 0.0171 | 0.2241 |
| CDKN1A_r2 vs CDKN1B | 0.7589 | 0.0691 | 0.2763 | 0.5481 | 0.0084 | 0.0146 | 0.0001 |
| CDKN1A_r2 vs TP53 | 0.0553 | 0.0193 | 0.1641 | 0.2897 | 0.4163 | 0.0135 | 0.3798 |
| CDKN1B vs TP53 | 0.1062 | 0.0186 | 0.1643 | 0.2881 | 0.2970 | 0.0143 | 0.2508 |

Mean of the six pairwise cosines 0.4330; joint activity-matched null mean 0.0427 (sd 0.1024, 95th percentile 0.2273); one-sided p = 0.000809.

Cosine of arrest profiles to inducer-compound classes, apoptosis ORFs and mitotic comparators (null = activity-matched random ORFs against the same target; `frac_null_ge_obs` is the fraction of the null at or above the observed cosine):

| arrest_profile | target | cosine | matched_null_mean | matched_null_sd | null_p95 | frac_null_ge_obs | z_vs_null |
|---|---|---|---|---|---|---|---|
| CDKN1A_r1 | DNA_damage class | 0.379 | 0.007 | 0.190 | 0.334 | 0.030 | 1.954 |
| CDKN1A_r1 | CDK4/6 class | 0.389 | -0.030 | 0.188 | 0.266 | 0.025 | 2.223 |
| CDKN1A_r1 | MDM2 class | 0.219 | 0.029 | 0.117 | 0.239 | 0.060 | 1.618 |
| CDKN1A_r1 | all 13 inducers | 0.378 | -0.005 | 0.183 | 0.289 | 0.025 | 2.093 |
| CDKN1A_r1 | apoptosis ORFs (FADD,FASLG,CASP8,TNFRSF10B) | -0.061 | 0.195 | 0.302 | 0.655 | 0.780 | -0.845 |
| CDKN1A_r1 | mitotic comparators | 0.116 | 0.062 | 0.150 | 0.341 | 0.355 | 0.363 |
| CDKN1A_r2 | DNA_damage class | 0.429 | 0.018 | 0.203 | 0.368 | 0.030 | 2.026 |
| CDKN1A_r2 | CDK4/6 class | 0.439 | -0.022 | 0.198 | 0.353 | 0.005 | 2.328 |
| CDKN1A_r2 | MDM2 class | 0.345 | 0.021 | 0.114 | 0.216 | 0.000 | 2.836 |
| CDKN1A_r2 | all 13 inducers | 0.447 | 0.002 | 0.192 | 0.359 | 0.005 | 2.312 |
| CDKN1A_r2 | apoptosis ORFs (FADD,FASLG,CASP8,TNFRSF10B) | 0.029 | 0.180 | 0.319 | 0.655 | 0.680 | -0.473 |
| CDKN1A_r2 | mitotic comparators | 0.182 | 0.069 | 0.158 | 0.347 | 0.220 | 0.717 |
| CDKN1B | DNA_damage class | 0.344 | 0.032 | 0.201 | 0.357 | 0.060 | 1.555 |
| CDKN1B | CDK4/6 class | 0.399 | -0.010 | 0.194 | 0.351 | 0.020 | 2.108 |
| CDKN1B | MDM2 class | 0.357 | 0.025 | 0.109 | 0.206 | 0.000 | 3.046 |
| CDKN1B | all 13 inducers | 0.389 | 0.015 | 0.189 | 0.334 | 0.035 | 1.977 |
| CDKN1B | apoptosis ORFs (FADD,FASLG,CASP8,TNFRSF10B) | 0.116 | 0.169 | 0.323 | 0.695 | 0.565 | -0.164 |
| CDKN1B | mitotic comparators | 0.151 | 0.077 | 0.162 | 0.348 | 0.305 | 0.459 |
| TP53 | DNA_damage class | -0.028 | 0.047 | 0.158 | 0.307 | 0.685 | -0.476 |
| TP53 | CDK4/6 class | -0.010 | 0.033 | 0.158 | 0.281 | 0.610 | -0.273 |
| TP53 | MDM2 class | -0.139 | 0.033 | 0.128 | 0.253 | 0.910 | -1.349 |
| TP53 | all 13 inducers | -0.052 | 0.044 | 0.162 | 0.298 | 0.730 | -0.591 |
| TP53 | apoptosis ORFs (FADD,FASLG,CASP8,TNFRSF10B) | 0.127 | 0.032 | 0.201 | 0.354 | 0.330 | 0.468 |
| TP53 | mitotic comparators | -0.049 | 0.045 | 0.131 | 0.250 | 0.775 | -0.725 |
| mean of 4 arrest profiles | DNA_damage class | 0.409 | 0.053 | 0.176 | 0.346 | 0.018 | 2.020 |
| mean of 4 arrest profiles | CDK4/6 class | 0.434 | -0.008 | 0.171 | 0.286 | 0.003 | 2.579 |
| mean of 4 arrest profiles | MDM2 class | 0.304 | 0.052 | 0.110 | 0.234 | 0.009 | 2.288 |
| mean of 4 arrest profiles | all 13 inducers | 0.425 | 0.031 | 0.170 | 0.316 | 0.007 | 2.324 |
| mean of 4 arrest profiles | apoptosis ORFs (FADD,FASLG,CASP8,TNFRSF10B) | 0.025 | 0.257 | 0.257 | 0.630 | 0.811 | -0.903 |
| mean of 4 arrest profiles | mitotic comparators | 0.152 | 0.118 | 0.140 | 0.338 | 0.425 | 0.236 |

## D3. Decomposition of the drug axis

Axis direction w = frozen coefficients (raw units) multiplied by the median plate negcon MAD of each feature on ORF plates, so that w acts on z profiles. Low-count direction = per-feature regression slope of z on negated count-z over all ORF treatment wells (76,053 wells). Apoptosis direction = mean consensus profile of FADD, FASLG, CASP8, TNFRSF10B.

| quantity | value | note |
|---|---|---|
| [reagent level] Spearman(axis score w.consensus, projection on apoptosis direction) | 0.3139 | 15,126 ORF reagents |
| [reagent level] Spearman(axis score, projection on low-count direction) | 0.3006 |  |
| [reagent level] Spearman(axis score, -count z from cell counts) | 0.1495 |  |
| [reagent level] rank R^2 of axis score on apoptosis + count projections | 0.1144 | rank-transformed OLS |
| [reagent level] rank R^2 of axis score on count projection alone | 0.0903 | rank-transformed OLS |
| cos(axis, apoptosis-ORF consensus) | 0.1125 | axis direction w = coef_raw * median plate MAD (ORF plates), z units |
| cos^2 (fraction of |w|^2 along apoptosis direction) | 0.0127 |  |
| cos(axis, low-cell-count direction) | 0.0808 | direction = per-feature slope of z on -count z over all ORF trt wells |
| cos^2 (fraction of |w|^2 along count direction) | 0.0065 |  |
| R^2 of w on span{apoptosis, count} | 0.0131 | fraction of |w|^2 in the 2-D span |
| cos(apoptosis-ORF, low-count direction) | 0.5590 |  |
| cos(axis, apoptosis component orthogonal to count) | 0.0812 |  |
| null: mean cos(axis, activity-matched random ORFs) | 0.0218 | n=600 reagents matched to the 4 apoptosis ORFs |
| null: 95th percentile | 0.0993 |  |
| percentile of apoptosis-ORF cos among all ORF reagents' cos(axis, .) | 97.8448 | apoptosis consensus is a mean of 4 genes, so it exceeds single-ORF values by construction of averaging |

Cosine of axis w with each apoptosis ORF consensus: FADD 0.100, FASLG 0.100, CASP8 0.108, TNFRSF10B 0.115.

Inducer compound consensus profiles against the apoptosis-ORF direction, low-count direction and the axis:

| compound | jcp | klass | n_wells | cos_apoptosis | pearson_apoptosis | cos_lowcount | cos_axis | norm_z |
|---|---|---|---|---|---|---|---|---|
| palbociclib | JCP2022_001418 | CDK4/6 | 10 | -0.054 | -0.031 | 0.471 | 0.086 | 80.251 |
| nutlin-3 | JCP2022_005677 | MDM2 | 19 | 0.158 | 0.182 | 0.537 | 0.239 | 28.224 |
| mitomycin C | JCP2022_019140 | DNA_damage | 5 | -0.099 | -0.076 | 0.410 | 0.068 | 124.267 |
| 9-aminocamptothecin | JCP2022_023138 | DNA_damage | 3 | 0.507 | 0.497 | 0.586 | 0.083 | 169.776 |
| 10-hydroxycamptothecin | JCP2022_028998 | DNA_damage | 10 | -0.065 | -0.047 | 0.415 | 0.066 | 145.756 |
| doxorubicin | JCP2022_063287 | DNA_damage | 15 | -0.019 | 0.001 | 0.317 | 0.058 | 150.948 |
| bleomycin | JCP2022_067004 | DNA_damage | 12 | -0.012 | 0.007 | 0.500 | 0.126 | 71.106 |
| cisplatin | JCP2022_073374 | DNA_damage | 5 | 0.252 | 0.259 | 0.235 | 0.282 | 21.235 |
| barasertib-HQPA | JCP2022_076804 | mitotic | 5 | 0.008 | 0.020 | 0.472 | 0.085 | 140.177 |
| ribociclib | JCP2022_078507 | CDK4/6 | 5 | -0.223 | -0.189 | 0.227 | 0.188 | 42.987 |
| volasertib | JCP2022_086230 | mitotic | 8 | 0.066 | 0.083 | 0.363 | 0.055 | 163.271 |
| idasanutlin | JCP2022_087049 | MDM2 | 8 | 0.073 | 0.077 | 0.143 | 0.298 | 21.522 |
| abemaciclib | JCP2022_092591 | CDK4/6 | 10 | 0.012 | 0.032 | 0.453 | 0.085 | 81.092 |
| etoposide | JCP2022_094347 | DNA_damage | 5 | -0.089 | -0.069 | 0.419 | 0.095 | 147.674 |
| hydroxyurea | JCP2022_095995 | DNA_damage | 15 | 0.000 | 0.029 | -0.020 | 0.384 | 12.752 |
| BI-2536 | JCP2022_105442 | mitotic | 10 | 0.181 | 0.188 | 0.497 | 0.041 | 149.290 |
| [class] DNA_damage |  | DNA_damage | 70 | 0.007 | 0.025 | 0.506 | 0.105 | 95.464 |
| [class] CDK4/6 |  | CDK4/6 | 25 | -0.073 | -0.045 | 0.456 | 0.104 | 64.005 |
| [class] MDM2 |  | MDM2 | 27 | 0.148 | 0.167 | 0.449 | 0.324 | 20.301 |
| [class] mitotic |  | mitotic | 23 | 0.115 | 0.127 | 0.449 | 0.067 | 147.956 |
| [class] inducers_all |  | inducers_all | 122 | 0.006 | 0.031 | 0.532 | 0.123 | 61.977 |

Class profile cosine to apoptosis direction versus activity-matched random ORFs (cosine of the class profile to each random ORF consensus):

| klass | obs_cos_apoptosis | null_mean_cos_random_ORF | null_p95 | null_max |
|---|---|---|---|---|
| inducers_all | 0.006 | 0.029 | 0.313 | 0.475 |
| DNA_damage | 0.007 | 0.038 | 0.335 | 0.510 |
| CDK4/6 | -0.073 | 0.009 | 0.305 | 0.458 |
| MDM2 | 0.148 | 0.036 | 0.207 | 0.310 |

## D4. Gene-anchored neighbourhood (description only, circular)

**EXPLORATORY, post-unblinding; circular risk:** CDKN1A and CDKN1B were the anchors, and CellAge status was visible in the unblinded main analysis. Query = mean of the unit consensus profiles of CDKN1A (both reagents averaged) and CDKN1B; ranking by cosine over 12,597 ORF genes; the two anchors are excluded. Active = any reagent with p(mAP) <= 0.01 against the structure-matched null (q_min column holds the minimum nominal p).

| nn_rank | symbol | cos_to_CDKN1A_CDKN1B_mean | cellage | mAP_max | q_min | count_z | log_count_change | main_axis_score | rank_main_axis |
|---|---|---|---|---|---|---|---|---|---|
| 1 | CDKN2C | 0.858 | none | 1.000 | 0.008 | -2.534 | -0.485 | -0.500 | 9513.000 |
| 2 | CDKN2D | 0.822 | none | 0.824 | 0.020 | -1.437 | -0.178 | -1.511 | 11996.000 |
| 3 | DYRK1B | 0.719 | none | 1.000 | 0.008 | -3.573 | -0.287 | -1.262 | 11710.000 |
| 4 | IFNA8 | 0.700 | none | 1.000 | 0.008 | -9.919 | -0.482 | -0.377 | 8892.000 |
| 5 | IFNW1 | 0.698 | none | 0.680 | 0.031 | -2.639 | -0.247 | 1.253 | 1497.000 |
| 6 | CKS1B | 0.698 | none | 0.503 | 0.071 | -0.886 | -0.058 | 0.192 | 5465.000 |
| 7 | IFNA4 | 0.692 | none | 1.000 | 0.008 | -1.982 | -0.168 | 0.732 | 2882.000 |
| 8 | SPSB1 | 0.669 | none | 1.000 | 0.008 | -2.556 | -0.285 | 6.445 | 25.000 |
| 9 | E2F7 | 0.661 | Induces | 0.838 | 0.019 | -2.882 | -0.335 | 0.241 | 5143.000 |
| 10 | APOBEC3A | 0.656 | none | 1.000 | 0.008 | -3.531 | -0.530 | 4.000 | 126.000 |
| 11 | FBXL12 | 0.654 | none | 1.000 | 0.008 | -6.641 | -0.339 | 6.955 | 19.000 |
| 12 | IFNB1 | 0.651 | none | 1.000 | 0.008 | -7.850 | -0.585 | 2.662 | 383.000 |
| 13 | SLC40A1 | 0.650 | none | 0.571 | 0.060 | 0.036 | 0.004 | -0.350 | 8746.000 |
| 14 | IFNA2 | 0.638 | none | 1.000 | 0.008 | -5.357 | -0.452 | 2.212 | 561.000 |
| 15 | IFNA14 | 0.636 | none | 1.000 | 0.008 | -9.348 | -0.673 | 2.561 | 418.000 |
| 16 | PIP4K2C | 0.632 | none | 0.682 | 0.031 | -2.756 | -0.218 | 0.751 | 2807.000 |
| 17 | CXCL1 | 0.628 | Induces | 0.233 | 0.179 | -1.606 | -0.152 | 0.137 | 5812.000 |
| 18 | SPSB4 | 0.627 | none | 1.000 | 0.008 | -3.452 | -0.460 | 3.672 | 167.000 |
| 19 | IFNA5 | 0.627 | none | 1.000 | 0.008 | -7.273 | -0.389 | 1.007 | 2019.000 |
| 20 | GSPT2 | 0.625 | none | 0.279 | 0.156 | -2.251 | -0.344 | -0.187 | 7814.000 |
| 21 | MSR1 | 0.623 | none | 1.000 | 0.008 | -2.756 | -0.246 | 1.440 | 1192.000 |
| 22 | PIAS4 | 0.619 | none | 0.558 | 0.064 | -0.593 | -0.146 | 0.249 | 5109.000 |
| 23 | IFNA10 | 0.613 | none | 0.413 | 0.098 | -10.746 | -0.853 | 0.973 | 2108.000 |
| 24 | LHX9 | 0.608 | none | 0.351 | 0.125 | -1.207 | -0.268 | 0.463 | 3953.000 |
| 25 | LINC00469 | 0.604 | none | 0.093 | 0.403 | -2.550 | -0.163 | -0.117 | 7403.000 |
| 26 | MAK | 0.602 | none | 0.214 | 0.194 | -0.316 | -0.055 | 0.758 | 2779.000 |
| 27 | XLOC_l2_005023 | 0.601 | none | 0.264 | 0.159 | -1.598 | -0.150 | -0.014 | 6750.000 |
| 28 | CHEK1 | 0.593 | Induces | 1.000 | 0.008 | -5.034 | -0.428 | 3.892 | 138.000 |
| 29 | IFNA1 | 0.593 | none | 0.647 | 0.042 | -2.368 | -0.201 | 1.094 | 1813.000 |
| 30 | OTUB2 | 0.590 | none | 0.282 | 0.152 | -1.261 | -0.106 | -0.105 | 7331.000 |
| 31 | PHKG2 | 0.590 | none | 1.000 | 0.008 | -4.040 | -0.378 | 2.767 | 353.000 |
| 32 | RIOK3 | 0.586 | none | 0.607 | 0.049 | -1.425 | -0.159 | 0.380 | 4361.000 |
| 33 | OCIAD2 | 0.585 | none | 0.179 | 0.229 | -1.755 | -0.193 | -0.012 | 6739.000 |
| 34 | E2F8 | 0.582 | none | 0.823 | 0.020 | -0.008 | -0.023 | -0.029 | 6844.000 |
| 35 | IFNL1 | 0.580 | none | 1.000 | 0.008 | -0.866 | -0.080 | 0.199 | 5417.000 |
| 36 | TRAPPC2B | 0.578 | none | 0.088 | 0.425 | -0.485 | -0.046 | 0.395 | 4301.000 |
| 37 | SPATA46 | 0.576 | none | 0.231 | 0.180 | -1.244 | -0.102 | -1.331 | 11794.000 |
| 38 | AMBN | 0.575 | none | 0.283 | 0.152 | -0.463 | -0.042 | -0.088 | 7215.000 |
| 39 | LSM14A | 0.575 | none | 0.553 | 0.064 | -1.575 | -0.161 | -1.103 | 11439.000 |
| 40 | TWF2 | 0.575 | none | 0.608 | 0.049 | -0.649 | -0.062 | 0.162 | 5643.000 |
| 41 | SPEG | 0.572 | none | 0.115 | 0.350 | -0.813 | -0.111 | 0.173 | 5579.000 |
| 42 | WBP4 | 0.570 | none | 0.085 | 0.441 | -3.756 | -0.450 | 1.870 | 727.000 |
| 43 | FMO1 | 0.567 | none | 0.041 | 0.598 | 1.134 | 0.115 | 0.853 | 2452.000 |
| 44 | EIF1B | 0.566 | none | 0.242 | 0.170 | -0.959 | -0.091 | 0.196 | 5436.000 |
| 45 | MBNL2 | 0.565 | none | 1.000 | 0.008 | -1.346 | -0.128 | 2.852 | 323.000 |
| 46 | C15orf54 | 0.565 | none | 0.394 | 0.107 | -2.592 | -0.246 | 0.049 | 6331.000 |
| 47 | C16orf72 | 0.563 | none | 0.481 | 0.072 | -1.004 | -0.080 | 0.335 | 4615.000 |
| 48 | E2F6 | 0.562 | none | 0.542 | 0.066 | -1.998 | -0.407 | -1.973 | 12272.000 |
| 49 | CLPS | 0.562 | none | 0.275 | 0.157 | -1.603 | -0.126 | 0.479 | 3877.000 |
| 50 | ZBTB48 | 0.561 | none | 0.421 | 0.095 | 0.047 | 0.017 | -0.192 | 7852.000 |

CellAge enrichment of the top 50 (Fisher exact, one-sided, versus the rest of the background; background rows exclude the 50):

| background | effect | top_n | top_hit | top_frac | bg_n | bg_hit | bg_frac | odds_ratio | p_greater |
|---|---|---|---|---|---|---|---|---|---|
| all other ORF genes | Induces | 50 | 3 | 0.0600 | 12545 | 262 | 0.0209 | 2.9924 | 0.0878 |
| all other ORF genes | Inhibits | 50 | 0 | 0.0000 | 12545 | 332 | 0.0265 | 0.0000 | 1.0000 |
| active genes only (any reagent p<=0.01) | Induces | 50 | 3 | 0.0600 | 626 | 26 | 0.0415 | 1.4730 | 0.3643 |
| active genes only (any reagent p<=0.01) | Inhibits | 50 | 0 | 0.0000 | 626 | 29 | 0.0463 | 0.0000 | 1.0000 |

Random-query null: for 1000 random pairs of active genes the top-50 neighbours contain a mean of 1.79 CellAge Induces genes (95th percentile 5, max 9); the observed count is 3; fraction of random queries at or above it 0.283.

## D5. Interpretable single features

Features present among the 614 matching AreaShape area/perimeter/form factor: Cytoplasm_AreaShape_Perimeter, Nuclei_AreaShape_Perimeter. **Not present** (no Area or FormFactor feature of any compartment): Cells_AreaShape_Area, Cytoplasm_AreaShape_Area, Nuclei_AreaShape_Area, Cells_AreaShape_FormFactor, Cytoplasm_AreaShape_FormFactor, Nuclei_AreaShape_FormFactor, Cells_AreaShape_Perimeter, Nuclei_Intensity_IntegratedIntensity_DNA, Cells_Intensity_IntegratedIntensity_DNA, Nuclei_Intensity_MeanIntensity_DNA. Present interpretable features used (28): AreaShape (non-Zernike), DNA intensity and child counts, listed in `d5_interpretable_features_long.tsv`. Cell count effect comes from all_cell_counts (log count change vs plate negcon median, and count z = robust z of log count).

Consensus z (median over wells, per-plate negcon re-centred) of selected features; percentile columns in the long table. A larger value means larger than negcon.

| gene | jcp | Cyto.Shape.Perimeter | Nuc.Shape.Perimeter | Cyto.Shape.Compactness | Nuc.Shape.Compactness | Cells.Shape.Solidity | Cells.Shape.Eccentricity | Cells.Int.MedianDNA | Cyto.Int.IntegratedDNA | Cyto.Int.MaxDNA | Nuc.Int.MADDNA | Cells.Int.MADDNA | count_z | log_count_change | mAP_pctile | main_axis_score |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| CDKN1A | JCP2022_900259 | 10.00 | 6.92 | -1.45 | 1.28 | 0.55 | -3.84 | -3.05 | 5.25 | -3.46 | -5.82 | -3.13 | -4.96 | -0.54 | 98.53 | 1.01 |
| CDKN1A | JCP2022_914383 | 5.49 | 3.19 | -0.76 | 0.85 | 0.57 | -3.19 | -2.65 | 1.41 | -3.86 | -2.96 | -1.98 | -2.12 | -0.32 | 98.53 | 0.09 |
| CDKN1B | JCP2022_905589 | 6.60 | 1.54 | -0.76 | 1.57 | -0.62 | -0.75 | -3.83 | 0.40 | -3.71 | -3.97 | -4.18 | -2.57 | -0.27 | 98.53 | 0.65 |
| TP53 | JCP2022_906628 | 0.95 | 0.06 | -0.18 | 0.03 | -0.86 | -0.09 | -0.08 | 0.42 | 0.05 | 0.28 | -0.39 | -1.59 | -0.27 | 30.38 | 1.12 |
| CDKN2A | JCP2022_909999 | -0.54 | -0.40 | 0.18 | 0.76 | -0.02 | -0.29 | 0.14 | -0.50 | 0.15 | 0.73 | 0.00 | 0.35 | 0.09 | 35.72 | -1.38 |
| RB1 | JCP2022_906410 | -0.66 | -0.49 | -0.22 | -0.18 | 0.47 | -1.97 | 0.75 | -0.27 | 0.08 | 0.35 | 0.38 | 0.62 | 0.08 | 54.65 | -0.20 |
| FADD | JCP2022_901878 | -4.59 | 2.08 | 2.01 | 2.65 | 2.42 | -5.26 | -3.20 | -9.57 | -3.40 | 4.23 | 3.46 | -11.15 | -1.15 | 98.53 | 12.22 |
| MMP7 | JCP2022_906168 | -0.45 | -0.21 | 0.40 | -8.43 | 0.12 | -0.77 | -0.88 | -0.85 | -1.74 | 0.64 | 1.79 | 0.60 | 0.08 | 86.63 | 9.49 |
| FASLG | JCP2022_900081 | -1.97 | 0.96 | -1.26 | 4.93 | -0.04 | -0.87 | -0.91 | -2.31 | -0.57 | 0.75 | 1.06 | -3.83 | -0.36 | 93.47 | 9.00 |
| GNA12 | JCP2022_910113 | -2.09 | -0.20 | 3.31 | -4.62 | -0.42 | -0.55 | 2.22 | -1.60 | 0.56 | -0.51 | 3.10 | 0.87 | 0.05 | 83.62 | 8.97 |
| ZIC1 | JCP2022_901670 | -3.47 | -4.54 | 4.69 | 3.86 | -3.39 | 3.92 | -0.19 | -4.23 | 2.09 | 10.00 | 6.10 | -1.46 | -0.24 | 98.53 | 8.58 |
| HIPK4 | JCP2022_914267 | -0.42 | 9.66 | -4.07 | 10.00 | 3.54 | -2.04 | 0.81 | -2.11 | -0.67 | 1.28 | 1.81 | -5.38 | -0.38 | 96.91 | 8.45 |
| CASP8 | JCP2022_909984 | -7.47 | -1.98 | -2.15 | 3.06 | 8.46 | -3.68 | 0.98 | -7.61 | -0.87 | 9.63 | 10.00 | -22.66 | -1.44 | 98.53 | 8.38 |
| TNFRSF10B | JCP2022_906827 | -10.00 | -3.76 | -3.81 | 1.15 | 8.63 | -6.99 | -0.93 | -6.21 | -2.20 | 5.01 | 10.00 | -15.65 | -1.06 | 98.53 | 8.37 |
| NUTM2F | JCP2022_911258 | 0.40 | 4.78 | 1.19 | 3.37 | 1.38 | -0.19 | -2.60 | -1.38 | 0.20 | 0.55 | 0.52 | -14.30 | -0.81 | 94.60 | 8.08 |
| FAM122A | JCP2022_904402 | -4.13 | 1.27 | 5.18 | 1.87 | -1.21 | 0.42 | 2.05 | -4.15 | -0.25 | 0.42 | 5.76 | -1.62 | -0.15 | 98.53 | 7.78 |

Sanity: Spearman correlation across ORF reagents between (w . consensus z, wellpos-corrected profiles) and the main-analysis primary axis score is 0.376 (approximate; plate scales differ).


## Sensitivity: no well-position correction (`WELLPOS=0 python3 diagnostics.py <dir>`, outputs in `sensitivity_no_wellpos/`)

Without the correction the reproduction of the main-analysis axis score from consensus profiles is Spearman 0.886 (with the correction 0.376), so the well-position correction changes what the frozen axis reads on ORF reagents; D3 axis numbers are therefore given for both versions. Without the correction replicate wells share a position effect and the structure-matched null mAP is 0.297 (mean) against a median real-reagent mAP of 0.227; D2 joint mean cosine 0.378 vs matched null 0.050 (p 0.0031); D4 Induces in top 50 2 (random-query null mean 1.67).

| quantity | value_with_wellpos | value_no_wellpos |
|---|---|---|
| [reagent level] Spearman(axis score w.consensus, projection on apoptosis direction) | 0.3139 | 0.1841 |
| [reagent level] Spearman(axis score, projection on low-count direction) | 0.3006 | 0.1479 |
| [reagent level] Spearman(axis score, -count z from cell counts) | 0.1495 | 0.2861 |
| [reagent level] rank R^2 of axis score on apoptosis + count projections | 0.1144 | 0.0354 |
| [reagent level] rank R^2 of axis score on count projection alone | 0.0903 | 0.0219 |
| cos(axis, apoptosis-ORF consensus) | 0.1125 | 0.1314 |
| cos^2 (fraction of |w|^2 along apoptosis direction) | 0.0127 | 0.0173 |
| cos(axis, low-cell-count direction) | 0.0808 | 0.0725 |
| cos^2 (fraction of |w|^2 along count direction) | 0.0065 | 0.0053 |
| R^2 of w on span{apoptosis, count} | 0.0131 | 0.0173 |
| cos(apoptosis-ORF, low-count direction) | 0.5590 | 0.4998 |
| cos(axis, apoptosis component orthogonal to count) | 0.0812 | 0.1099 |
| null: mean cos(axis, activity-matched random ORFs) | 0.0218 | 0.0278 |
| null: 95th percentile | 0.0993 | 0.1082 |
| percentile of apoptosis-ORF cos among all ORF reagents' cos(axis, .) | 97.8448 | 98.8629 |

D1 percentiles with and without the correction:

| gene | jcp | mAP_pctile_with_wellpos | dist_pctile_with_wellpos | mAP_pctile_no_wellpos | dist_pctile_no_wellpos |
|---|---|---|---|---|---|
| CDKN2A | JCP2022_909999 | 35.72 | 8.38 | 44.17 | 14.78 |
| CDKN1A | JCP2022_900259 | 98.53 | 99.80 | 98.18 | 98.36 |
| CDKN1A | JCP2022_914383 | 98.53 | 98.23 | 98.18 | 92.77 |
| CDKN1B | JCP2022_905589 | 98.53 | 98.31 | 98.18 | 92.41 |
| TP53 | JCP2022_906628 | 30.38 | 8.36 | 29.67 | 36.60 |
| RB1 | JCP2022_906410 | 54.65 | 38.32 | 36.27 | 21.89 |
| FADD | JCP2022_901878 | 98.53 | 99.97 | 98.18 | 99.21 |
| FASLG | JCP2022_900081 | 93.47 | 99.25 | 88.22 | 97.72 |
| CASP8 | JCP2022_909984 | 98.53 | 100.00 | 98.18 | 99.91 |
| TNFRSF10B | JCP2022_906827 | 98.53 | 99.99 | 98.18 | 99.37 |
