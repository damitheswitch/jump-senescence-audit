# Route B gate plan: does PERISCOPE show a p53-dependent arrest phenotype?

*Fixed 1 December 2026, before any PERISCOPE profile was loaded. No em-dashes by design.*

**Question for the gate.** Before ranking 20,000 knockouts, can PERISCOPE see p53 activation at all, and is the effect specific to the cell line with working p53? If not, Route B cannot work, and nothing genome-wide gets scored.

**Data.** PERISCOPE (cpg0021) guide-level feature-selected profiles for A549 and HeLa DMEM, with the gene-level aggregated files as a cross-check. See `scratch_subagents/periscope_profiles.md`.

**Genes the gate may look at (controls only).** Non-targeting or other negative-control guides; MDM2; PPM1D; TP53; CDKN1A; USP7. These become reference genes and can never be test genes later. No other gene may be scored or ranked; the code asserts this.

**Readouts.**
- Activity: for each control gene, the guide-level replicate consistency against negative controls. Each of the 4 guides counts as a replicate. The statistic is mAP with cosine similarity, against a null built from negative-control guides.
- Shape similarity: the cosine between gene consensus profiles.

**Gate rules.**
- GB1: MDM2 knockout is active in A549 (p at most 0.01), and so is at least one of PPM1D or USP7.
- GB2: in A549, the MDM2 consensus profile has cosine at least 0.3 with the PPM1D or USP7 profile, whichever is active. This is a shared p53-activation shape.
- GB3 (the p53-dependence test): MDM2 activity is lower in HeLa than in A549. Specifically, the HeLa MDM2 mAP percentile is at least 25 points below A549's, or MDM2 is not active in HeLa at all.
- GB4 (sanity, report only): TP53 knockout activity in each line.

**Decision.** GB1 to GB3 all pass: GO, and preregister the genome-wide Route B analysis with independent labels (hUSI RPE1 per-perturbation senescence scores and CellAge, both with essentiality matching). GB1 fails: NO-GO, because PERISCOPE cannot see p53 activation. GB1 and GB2 pass but GB3 fails: CONDITIONAL. The phenotype would then not be p53-dependent in this data, and the p53 contrast at the heart of Route B is lost.

**Thresholds** are my choices (ASSUMPTION), set before loading the data.
