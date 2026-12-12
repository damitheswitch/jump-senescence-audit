# Route A results (Phase 2)

Preregistration `06_Preregistration_RouteA.md` (sha256 cc4a9efb2456da076a45c672c25fe912e5b04c8ed82a63c2ee438f39b3904ab3). Frozen exclusion list, reference directions, ORF activity table and slam_common.py were verified by hash before scoring. One-sided alpha 0.025 for HA1 (two attempts at the same question). Scores are cosines to the frozen a*; gene score = median over the gene's active reagents; background = all non-excluded active genes of that modality.

Counts: ORF non-excluded active genes 638 (Induces 27, Inhibits 28). CRISPR non-excluded active genes 223 (Inhibits 29, Induces 8).

## Verdicts

| hypothesis | number | rule | result |
|---|---|---|---|
| HA1 (primary, ORF Induces vs rest, Mann-Whitney) | AUC 0.549 (95% bootstrap 0.442 to 0.650), p 0.1946 | p at most 0.025 | FAIL |
| HA1b (AUC Induces minus AUC Inhibits) | -0.028 (AUC Inhibits 0.577; 95% bootstrap -0.175 to 0.131), one-sided p 0.6265 | p at most 0.05 | FAIL |
| HA1c (Fisher, Induces in top 5%) | top 32, 1 Induces; OR 0.72 (95% 0.02 to 4.69), p 0.7581 | none (descriptive) | not graded |
| HA2 (CDK inhibitors vs activity-matched compounds) | AUC 0.514 (95% bootstrap 0.399 to 0.626); pairwise AUC 0.485; 34 CDK inhibitors, 340 matched of a pool of 4127 | AUC at least 0.65 | FAIL |
| HA3 (CRISPR Inhibits vs rest, Mann-Whitney) | AUC 0.368 (0.260 to 0.469), one-sided p 0.9892 | none (descriptive) | not graded |

## HA1 family, comparison rows (same non-excluded active ORF genes)

| score | n genes | missing | HA1 AUC (95%) | HA1 p | AUC Inhibits | HA1b diff, p | HA1c top-5% Induces / OR (95%) / p |
|---|---|---|---|---|---|---|---|
| arrest-state (a*) | 638 | 0 | 0.549 (0.442 to 0.650) | 0.1946 | 0.577 | -0.028, 0.6265 | 1 of 32 / 0.72 (0.02 to 4.69) / 0.7581 |
| old projection axis | 638 | 0 | 0.594 (0.489 to 0.691) | 0.0493 | 0.512 | 0.082, 0.1400 | 2 of 32 / 1.55 (0.17 to 6.72) / 0.3978 |
| count-only | 638 | 0 | 0.476 (0.371 to 0.580) | 0.6645 | 0.480 | -0.004, 0.5280 | 0 of 32 / 0.32 (0.00 to 2.80) / 1.0000 |

## HA3 family, comparison rows (CRISPR, Inhibits expected high)

| score | n genes | missing | AUC Inhibits (95%) | p | AUC Induces | top-5% Inhibits / OR / p |
|---|---|---|---|---|---|---|
| arrest-state (a*) | 223 | 0 | 0.368 (0.260 to 0.469) | 0.9892 | 0.492 | 1 of 12 / 0.59 / 0.8205 |
| old projection axis | 222 | 1 | 0.699 (0.592 to 0.795) | 0.0003 | 0.505 | 1 of 12 / 0.62 / 0.8103 |
| count-only | 222 | 1 | 0.645 (0.518 to 0.759) | 0.0067 | 0.374 | 4 of 12 / 3.88 / 0.0493 |

## CRISPR preprocessing change (lead decision)

CRISPR was re-run with plate re-centring only (no well-position correction). Active reagents: 239 now, 349 in the frozen table (with correction), 145 in both. The frozen reference directions are ORF-only and unchanged. Table: `activity_crispr_platecentred.tsv`.

## Top 30 non-excluded arrest-state ORF genes

| rank | symbol | arrest score | CellAge | active reagents | old projection | count-only |
|---|---|---|---|---|---|---|
| 1 | PEX5 | 0.481 | none | 1 | 0.90 | 2.00 |
| 2 | MARCKSL1 | 0.457 | none | 1 | -0.79 | -0.67 |
| 3 | SLC24A5 | 0.443 | none | 1 | 1.37 | 4.25 |
| 4 | NOTCH2NLA | 0.430 | none | 1 | 0.34 | 0.61 |
| 5 | HS2ST1 | 0.428 | Inhibits | 1 | 0.56 | -0.56 |
| 6 | SGK1 | 0.423 | Inhibits | 1 | -0.77 | 1.86 |
| 7 | FEN1 | 0.407 | none | 1 | -0.41 | 0.93 |
| 8 | CALM2 | 0.388 | none | 1 | 1.75 | 0.23 |
| 9 | VSIG1 | 0.381 | none | 1 | -1.03 | 0.26 |
| 10 | MAP3K15 | 0.379 | none | 1 | 3.75 | 4.13 |
| 11 | MAP3K2 | 0.378 | none | 1 | 2.61 | 5.66 |
| 12 | MYOZ2 | 0.378 | none | 1 | 1.08 | 1.65 |
| 13 | BTN3A3 | 0.374 | none | 1 | -1.60 | -0.23 |
| 14 | SLC27A3 | 0.371 | none | 1 | 0.29 | 0.04 |
| 15 | RFTN1 | 0.370 | none | 1 | -0.38 | -0.16 |
| 16 | FAM43A | 0.368 | none | 1 | 0.90 | 0.23 |
| 17 | IFNA7 | 0.367 | none | 1 | 0.26 | 3.53 |
| 18 | MAP3K8 | 0.364 | none | 1 | 2.19 | 1.94 |
| 19 | GADD45G | 0.357 | Induces | 1 | 2.04 | 1.38 |
| 20 | NIT1 | 0.357 | none | 1 | 0.52 | 3.45 |
| 21 | SPAG9 | 0.352 | Inhibits | 1 | 0.04 | 1.46 |
| 22 | YWHAG | 0.351 | none | 1 | -0.16 | 0.07 |
| 23 | QKI | 0.351 | none | 1 | -1.25 | 0.65 |
| 24 | NAF1 | 0.347 | none | 1 | 2.24 | 0.76 |
| 25 | KCNJ6 | 0.346 | none | 1 | -1.40 | 0.25 |
| 26 | PRR15 | 0.341 | none | 1 | 0.18 | 0.01 |
| 27 | UGCG | 0.338 | none | 1 | 1.42 | 0.78 |
| 28 | DNPH1 | 0.337 | none | 1 | 0.15 | -0.72 |
| 29 | RPL13A | 0.332 | none | 1 | -0.24 | -0.33 |
| 30 | STRN | 0.332 | none | 1 | 0.66 | 0.87 |

## Top 30 non-excluded arrest-state CRISPR knockouts

| rank | symbol | arrest score | CellAge | active reagents | old projection | count-only |
|---|---|---|---|---|---|---|
| 1 | ZNHIT3 | 0.293 | none | 1 | 0.41 | 1.76 |
| 2 | SOCS5 | 0.275 | none | 1 | 0.15 | 3.35 |
| 3 | SLC29A2 | 0.252 | none | 1 | 2.45 | 2.34 |
| 4 | COPS2 | 0.243 | none | 1 | 4.45 | 3.22 |
| 5 | POLA1 | 0.233 | none | 1 | 3.87 | 6.14 |
| 6 | APOC4 | 0.230 | none | 1 | 1.17 | 4.82 |
| 7 | DDB1 | 0.223 | Inhibits | 1 | 4.62 | 6.82 |
| 8 | PGD | 0.223 | none | 1 | 1.36 | 4.45 |
| 9 | CHST8 | 0.219 | none | 1 | 0.26 | 4.08 |
| 10 | E4F1 | 0.217 | none | 1 | 4.03 | 3.85 |
| 11 | RAB4B | 0.213 | none | 1 | 0.86 | 2.66 |
| 12 | PRSS35 | 0.208 | none | 1 | 2.96 | 4.15 |
| 13 | ZFP90 | 0.204 | none | 1 | 3.28 | 4.39 |
| 14 | NEDD8 | 0.196 | none | 1 | 5.98 | 2.83 |
| 15 | APOE | 0.195 | none | 1 | 2.90 | 3.57 |
| 16 | CCT5 | 0.192 | none | 1 | 3.80 | 5.21 |
| 17 | NAV1 | 0.189 | none | 1 | 0.75 | 5.37 |
| 18 | DCLRE1C | 0.187 | none | 1 | 3.67 | 5.39 |
| 19 | APOC2 | 0.184 | none | 1 | 2.11 | 2.76 |
| 20 | PDE1B | 0.183 | none | 1 | 5.40 | 5.33 |
| 21 | PRIM2 | 0.179 | none | 1 | 3.72 | 5.47 |
| 22 | PPP1CB | 0.174 | none | 1 | 3.48 | 4.35 |
| 23 | TONSL | 0.174 | none | 1 | 6.86 | 4.82 |
| 24 | TULP1 | 0.173 | none | 1 | 3.49 | 5.09 |
| 25 | ABCE1 | 0.170 | none | 1 | 4.64 | 6.04 |
| 26 | CYP2A7 | 0.169 | none | 1 | 0.96 | 4.39 |
| 27 | CDK20 | 0.166 | none | 1 | 4.41 | 4.66 |
| 28 | PRPF4B | 0.165 | none | 1 | 5.11 | 2.70 |
| 29 | STAR | 0.164 | none | 1 | 4.79 | 5.82 |
| 30 | JOSD2 | 0.163 | none | 1 | 1.24 | 1.29 |

## HA2 per-compound table

Matched mean score is the mean over the 10 activity-matched non-CDK compounds; fraction below counts matched compounds with a lower score than the CDK inhibitor.

| compound | wells | activity | arrest score | matched mean activity | matched mean score | fraction matched below |
|---|---|---|---|---|---|---|
| SU9516 | 3 | 154.66 | 0.403 | 153.70 | 0.064 | 0.90 |
| RX-3117 | 5 | 96.91 | 0.315 | 96.82 | -0.089 | 1.00 |
| aminopurvalanol-a | 145 | 107.05 | 0.235 | 105.89 | -0.140 | 1.00 |
| PHA-793887 | 302 | 116.51 | 0.226 | 116.42 | -0.083 | 0.90 |
| BMS-265246 | 13 | 50.95 | 0.203 | 50.92 | -0.090 | 1.00 |
| purvalanol-A | 156 | 90.53 | 0.118 | 90.50 | -0.126 | 1.00 |
| ON123300 | 12 | 107.97 | 0.077 | 108.18 | -0.062 | 0.80 |
| Ro-3306 | 8 | 44.74 | 0.076 | 44.78 | -0.051 | 0.90 |
| NSC-625987 | 145 | 34.68 | 0.071 | 34.68 | -0.019 | 0.80 |
| R547 | 8 | 156.82 | 0.054 | 159.91 | 0.015 | 0.70 |
| AT-7519 | 10 | 58.56 | 0.052 | 58.63 | -0.010 | 0.70 |
| AZD5438 | 5 | 104.78 | 0.011 | 103.67 | -0.130 | 0.80 |
| NU-6027 | 5 | 37.98 | -0.018 | 37.97 | -0.134 | 0.90 |
| BMS-387032 | 5 | 75.72 | -0.026 | 75.82 | -0.062 | 0.70 |
| THZ1 | 13 | 189.24 | -0.063 | 189.09 | -0.123 | 0.80 |
| indirubin | 5 | 44.41 | -0.067 | 44.43 | -0.045 | 0.40 |
| CGP-74514 | 3 | 175.10 | -0.073 | 171.74 | -0.127 | 0.80 |
| P276-00 | 8 | 144.32 | -0.100 | 144.36 | -0.069 | 0.30 |
| PHA-848125 | 10 | 146.38 | -0.115 | 146.35 | -0.068 | 0.50 |
| JNJ-7706621 | 13 | 49.63 | -0.125 | 49.62 | -0.057 | 0.30 |
| BS-181 | 5 | 29.72 | -0.140 | 29.72 | -0.109 | 0.30 |
| 7-hydroxystaurosporine | 149 | 188.89 | -0.145 | 189.08 | -0.065 | 0.20 |
| LY2857785 | 5 | 174.22 | -0.156 | 173.71 | -0.108 | 0.00 |
| TG-02 | 149 | 178.50 | -0.165 | 179.38 | -0.083 | 0.10 |
| RGB-286638 | 156 | 154.01 | -0.167 | 153.43 | 0.036 | 0.00 |
| alvocidib | 16 | 176.68 | -0.178 | 176.49 | -0.111 | 0.10 |
| THZ2 | 8 | 181.39 | -0.185 | 183.01 | -0.087 | 0.00 |
| kenpaullone | 5 | 33.61 | -0.189 | 33.61 | -0.064 | 0.20 |
| dinaciclib | 5 | 174.61 | -0.194 | 167.45 | -0.081 | 0.10 |
| CT7001 | 3 | 172.28 | -0.210 | 169.90 | -0.101 | 0.00 |
| indirubin-3-monoxime | 8 | 37.53 | -0.219 | 37.51 | -0.069 | 0.10 |
| CGP-60474 | 5 | 157.67 | -0.222 | 157.73 | 0.004 | 0.10 |
| arcyriaflavin-a | 146 | 99.43 | -0.263 | 99.26 | -0.082 | 0.10 |
| roscovitine | 10 | 29.58 | -0.308 | 29.58 | -0.018 | 0.00 |

## Method notes and limitations

- The literature-size (gene2pubmed) null was not run; the host is unreachable (proxy 403).
- HA1b is read as: AUC of Induces genes against all other genes minus AUC of Inhibits genes against all other genes, bootstrap over genes (2000 resamples, seed 20261202), one-sided.
- AUC intervals resample each group with replacement (2000 resamples, seed 20261202).
- Old projection and count-only scores are the frozen gene scores in `results/main/*_gene_scores.tsv`, restricted to the same genes. The old CRISPR table lacks PLK1 (removed in the main analysis); such genes show as missing.
- HA2 compound score: per-plate DMSO robust z on 610 features, clip +-10, median over wells, cosine to a*. Activity: median over wells of the Euclidean distance from the plate DMSO mean z. Matching greedy in a seeded random CDK-inhibitor order, 10 nearest without replacement. Only compounds with a Drug Repurposing Hub MoA were read.
- Frozen hashes verified: exclusion_list.txt 37b8ce9c3e0f, reference_directions.tsv 12773a9af1a6, activity_orf.tsv 6b2fd3169cbd, activity_crispr.tsv 5305d9c84c29; slam_common.py 4eb25cfd9284; freeze-phase function hash unchanged.
