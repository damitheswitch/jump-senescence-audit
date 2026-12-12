# Primary result: the preregistered hypothesis is falsified

*1 December 2026. Lead review of results/main/ (code/main.py, SELFTEST: PASS). No em-dashes by design.*

## Verdict

All three preregistered falsifiers were triggered, on the primary axis and on both sensitivity axes. A morphology axis learned from senescence-inducing drugs in JUMP does **not** rank the canonical senescence genes highly, has **no** CellAge content in the ORF data, and adds **nothing** over cell count. This should be reported as a negative result. It must not be described as a senescence map.

## Numbers (FACT, from results/main/*.tsv)

| Test | Rule | Primary | S1 (no count proxies) | S2 (hand-picked) | Count only |
|---|---|---|---|---|---|
| H1: held-out ORFs in top 5% | at least 3 of 4 | 0 of 4 (F1) | 0 of 4 | 2 of 4 | 1 of 4 |
| H2 ORF, CellAge Induces, OR (95% CI) | CI above 1 | 1.07 (0.57 to 1.84) (F2) | 1.15 (0.63 to 1.95) | 1.07 (0.57 to 1.85) | 0.59 (0.25 to 1.19) |
| H2 CRISPR, CellAge Inhibits, OR | descriptive | 2.57 (1.76 to 3.66) | 2.33 | 2.48 | 3.71 (2.66 to 5.10) |
| H3 ORF, log OR axis minus count | CI above 0 | +0.57 (-0.20 to 1.53) (F3) | +0.64 | +0.57 | |
| H3 CRISPR | CI above 0 | -0.36 (-0.71 to -0.05) (F3) | -0.46 | -0.40 | |

Held-out ORF ranks (primary, of 12,597 genes): TP53 1,740; CDKN1B 3,199; CDKN1A 3,596; CDKN2A 11,856. ORF split-half replication rho 0.63, so the ranking is reproducible: it is the biology of the axis that fails, not noise.

## What the axis actually measures (INFERENCE from the top genes)

- Top ORFs are FADD, FASLG, CASP8 and TNFRSF10B: the extrinsic apoptosis pathway. Top CRISPR knockouts are essential genes (NXF1, KIF23, RRM2, RPA1, POLR2A). So the drug axis captures cell death and generic loss of fitness. The drug classes used (DNA damage, CDK4/6, MDM2) all kill or stop U-2 OS cells within 48 h, and that is what the classifier learned.
- The CRISPR CellAge enrichment is real but is better explained by essentiality: the count-only ranking shows it more strongly than the axis does.

## Two observations that are not results

1. **CDKN2A (p16) ORF shows no effect at all.** It neither lowers cell count (count rank 9,665) nor moves morphology. Either the construct did not express, or 48 h is too short. It was therefore a failed positive control in this dataset, not evidence against the axis. I cannot check expression from profiles alone.
2. **The hand-picked score S2 ranks CDKN1A 20th and CDKN1B 66th.** This is suggestive of a real "p21/p27 arrest shape" (larger cytoplasm, different DNA staining). But S2's features were picked after the gate, S2 passed only 2 of 4, and its correlation with the primary axis is -0.13. It is a hypothesis for a new, separately preregistered test, not a finding.

## What would be needed to rescue the question

- A positive control that is known to work in this data: a gene whose overexpression is known to give an enlarged, flat, arrested U-2 OS cell at 48 h. Without one, a negative cannot be told apart from a short assay.
- Training on a cleaner phenotype than drug-induced damage, which mixes death and arrest. For example, the training set could use the ORFs that lower count without apoptosis markers. This changes the design and would need a fresh preregistration with new held-out genes.
- An assay of days, not hours. JUMP cannot provide this.

## Caveats on this verdict

- One cell line, one time point per modality, one ORF source and one CRISPR source.
- The ORF bridge (G3) rested on only 4 compounds, so the scale transfer to ORF plates is weakly supported. This could depress the H1 ranks. It cannot explain the apoptosis genes topping the list, though.
- Doxorubicin JCP2022_063287 is annotated as epirubicin in the Drug Repurposing Hub. The two share one stereo-flat InChIKey, so this does not change the design.
