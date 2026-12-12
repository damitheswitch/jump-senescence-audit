# Route B gate report

Generated 2026-12-01T10:22:51+00:00. Plan: 07_RouteB_Gate_Plan.md (not edited). Seed 20261203, null sets B=10000 per guide-count.

## Method as run

- Negative controls: label `nontargeting` in Metadata_Foci_Barcode_MatchedTo_GeneCode. Guides: A549 454; HeLa_DMEM 454. HeLa also carries 100 `negCtrl` guides; not used (kept one label, same in both lines).
- Guide counts per gate gene: A549: {'MDM2': 4, 'PPM1D': 4, 'TP53': 4, 'CDKN1A': 4, 'USP7': 4}; HeLa_DMEM: {'MDM2': 5, 'PPM1D': 4, 'TP53': 6, 'CDKN1A': 4, 'USP7': 4}.
- The guide-level files hold one median-merged row per guide, with no per-guide replicate wells. So the stated fallback was used: guides are the replicates of the gene, null = random sets of NC guides of the same size as the gene's guide set (A549: 4; HeLa MDM2 has 5 guides in the file, TP53 6, so those use size 5 and 6 nulls). All guides in the file for a gene are used.
- mAP: each guide of the set is a query, cosine similarity, positives = other guides of the set, negatives = all NC guides (null: all NC guides not in the random set). AP averaged over queries. p = (1 + #null >= obs) / (1 + B). Percentile = 100 x fraction of the null below observed (ties half). Active = p <= 0.01. With B=10000 the smallest possible p is 0.0001.
- Consensus profile = mean of the gene's guide profiles (features as supplied, feature-selected, normalized). Each line uses its own feature set.
- Only NC guides and MDM2, PPM1D, TP53, CDKN1A, USP7 rows were retained at load time; scoring code asserts the gene is in this set. No other gene was scored or ranked. (CDKN1A and TP53 are reported only; they are outside GB1 to GB3.)

## Activity

line|gene|k_guides|mAP|null_mean|p|percentile|active
A549|MDM2|4|0.03703|0.01874|0.09229|90.78|False
A549|PPM1D|4|0.01534|0.01874|0.35386|64.62|False
A549|TP53|4|0.09175|0.01874|0.0233|97.68|False
A549|CDKN1A|4|0.0969|0.01874|0.0178|98.23|False
A549|USP7|4|0.20231|0.01874|0.0003|99.98|True
HeLa_DMEM|MDM2|5|0.00893|0.02135|0.9702|2.98|False
HeLa_DMEM|PPM1D|4|0.00592|0.01919|0.9975|0.25|False
HeLa_DMEM|TP53|6|0.04953|0.0235|0.06979|93.03|False
HeLa_DMEM|CDKN1A|4|0.0054|0.01919|1.0|0.0|False
HeLa_DMEM|USP7|4|0.30969|0.01919|0.0001|100.0|True


## Cosines between consensus profiles

line|pair|cosine_guide_consensus|cosine_gene_aggregated_file
A549|MDM2-PPM1D|0.2449|0.2424
A549|MDM2-USP7|0.0576|0.1851
A549|MDM2-TP53|-0.0242|0.068
HeLa_DMEM|MDM2-PPM1D|0.0668|0.2684
HeLa_DMEM|MDM2-USP7|-0.1175|0.0825
HeLa_DMEM|MDM2-TP53|-0.1344|0.2339


## Rules

- GB1 (A549 MDM2 p <= 0.01 and PPM1D or USP7 p <= 0.01): MDM2 p=0.09229, PPM1D p=0.35386, USP7 p=0.00030; active partners: ['USP7']. **FAIL**
- GB2 (A549 cosine of MDM2 with an active partner >= 0.3): MDM2-PPM1D 0.2449, MDM2-USP7 0.0576; rule evaluated on active partners only (['USP7']), max taken if both active. **FAIL**
- GB3 (HeLa MDM2 not active, or percentile gap >= 25.0): A549 MDM2 percentile 90.78, HeLa 2.98, gap 87.80; HeLa MDM2 p=0.97020 (active=False). **PASS**
- GB4 (report only): TP53 A549 mAP 0.0917 p=0.02330; HeLa mAP 0.0495 p=0.06979.

## Decision: **NO-GO**

Caveats: the thresholds are the plan's assumptions. Gene-level aggregated files were used only for the cosine cross-check. HeLa has extra guides for some genes, so its nulls differ in set size.
