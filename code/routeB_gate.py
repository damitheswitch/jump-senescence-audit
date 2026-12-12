#!/usr/bin/env python3 -I
"""Route B gate (07_RouteB_Gate_Plan.md). Only negative-control guides and the 6 gate genes are loaded
or scored. Run: python3 -I routeB_gate.py DATA_DIR OUT_DIR"""
import sys, os, gzip, hashlib, platform, datetime
import numpy as np, pandas as pd, scipy

DATA, OUT = sys.argv[1], sys.argv[2]
SEED = 20261203
NULL_B = 10000
GENE_COL, GUIDE_COL = "Metadata_Foci_Barcode_MatchedTo_GeneCode", "Metadata_Foci_Barcode_MatchedTo_Barcode"
NC_LABEL = "nontargeting"
GATE_GENES = ["MDM2", "PPM1D", "TP53", "CDKN1A", "USP7"]   # plus NC label = the 6 allowed labels
ALLOWED = set(GATE_GENES) | {NC_LABEL}
LINES = {"A549": ("A549_guide.csv.gz", "A549_gene.csv.gz"),
         "HeLa_DMEM": ("HeLa_DMEM_guide.csv.gz", "HeLa_DMEM_gene.csv.gz")}
P_ACTIVE, COS_MIN, PCT_GAP = 0.01, 0.3, 25.0
os.makedirs(OUT, exist_ok=True)

def load(path):
    """Chunked read; keep only allowed rows. Other genes are dropped here and never touched again."""
    parts = []
    for ch in pd.read_csv(path, chunksize=5000, low_memory=False):
        parts.append(ch[ch[GENE_COL].isin(ALLOWED)])
    df = pd.concat(parts, ignore_index=True)
    assert set(df[GENE_COL]) <= ALLOWED
    return df

def unit(X):
    return X / np.linalg.norm(X, axis=1, keepdims=True)

def ap_set(S_pos_idx_sim):
    pass

def map_cosine(Xpos, Xneg):
    """mAP, cosine similarity. Queries = each positive guide; positives = other guides of the set;
    negatives = Xneg rows. AP per query, averaged over queries."""
    P, N = unit(Xpos), unit(Xneg)
    k = len(P); aps = []
    for i in range(k):
        pos = np.delete(P, i, axis=0) @ P[i]
        neg = N @ P[i]
        sims = np.concatenate([pos, neg]); lab = np.r_[np.ones(len(pos)), np.zeros(len(neg))]
        o = np.argsort(-sims, kind="stable"); l = lab[o]
        prec = np.cumsum(l) / np.arange(1, len(l) + 1)
        aps.append(prec[l == 1].mean())
    return float(np.mean(aps))

def score_gene(gene, X_by_gene, NT, rng_null_stats):
    assert gene in ALLOWED and gene != NC_LABEL, f"refusing to score {gene}"
    Xg = X_by_gene[gene]
    obs = map_cosine(Xg, NT)
    null = rng_null_stats[len(Xg)]
    p = (1 + np.sum(null >= obs)) / (1 + len(null))
    pct = 100.0 * (np.mean(null < obs) + 0.5 * np.mean(null == obs))
    return obs, p, pct

def cos(a, b):
    return float(a @ b / (np.linalg.norm(a) * np.linalg.norm(b)))

res, prov, cons = {}, [], {}
rows_tbl, cos_tbl, ncinfo = [], [], []
for line, (gf, genef) in LINES.items():
    gp, gnp = os.path.join(DATA, gf), os.path.join(DATA, genef)
    for p in (gp, gnp):
        prov.append((os.path.basename(p), os.path.getsize(p), hashlib.sha256(open(p, "rb").read()).hexdigest()))
    df = load(gp)
    feats = [c for c in df.columns if not c.startswith("Metadata")]
    assert not df[feats].isna().any().any(), "NaN in loaded rows"
    NT = df.loc[df[GENE_COL] == NC_LABEL, feats].to_numpy(float)
    X = {g: df.loc[df[GENE_COL] == g, feats].to_numpy(float) for g in GATE_GENES}
    ncinfo.append((line, len(NT), {g: len(X[g]) for g in GATE_GENES}, len(feats)))
    rng = np.random.default_rng(SEED + (0 if line == "A549" else 1))
    ks = sorted({len(v) for v in X.values()})
    null = {}
    for k in ks:
        vals = np.empty(NULL_B)
        for b in range(NULL_B):
            idx = rng.choice(len(NT), k, replace=False)
            rest = np.delete(np.arange(len(NT)), idx)
            vals[b] = map_cosine(NT[idx], NT[rest])
        null[k] = vals
    res[line] = {}
    for g in GATE_GENES:
        obs, p, pct = score_gene(g, X, NT, null)
        res[line][g] = dict(k_guides=len(X[g]), mAP=obs, null_mean=null[len(X[g])].mean(), p=p, percentile=pct, active=p <= P_ACTIVE)
        rows_tbl.append(dict(line=line, gene=g, **res[line][g]))
    cons[line] = {g: X[g].mean(axis=0) for g in GATE_GENES}
    # gene-level cross-check (report only; same 5 genes, no others scored)
    gl = load(gnp)
    gfeats = [c for c in gl.columns if not c.startswith("Metadata")]
    gl = gl.set_index(GENE_COL)
    for a, b in [("MDM2", "PPM1D"), ("MDM2", "USP7"), ("MDM2", "TP53")]:
        cg = cos(gl.loc[a, gfeats].to_numpy(float), gl.loc[b, gfeats].to_numpy(float)) if a in gl.index and b in gl.index else float("nan")
        cos_tbl.append(dict(line=line, pair=f"{a}-{b}", cosine_guide_consensus=cos(cons[line][a], cons[line][b]), cosine_gene_aggregated_file=cg))

T = pd.DataFrame(rows_tbl); T.to_csv(os.path.join(OUT, "activity_table.csv"), index=False)
C = pd.DataFrame(cos_tbl); C.to_csv(os.path.join(OUT, "cosine_table.csv"), index=False)

A, H = res["A549"], res["HeLa_DMEM"]
gb1_m = A["MDM2"]["active"]; act = [g for g in ("PPM1D", "USP7") if A[g]["active"]]
GB1 = bool(gb1_m and act)
cs = {g: C[(C.line == "A549") & (C.pair == f"MDM2-{g}")].cosine_guide_consensus.iloc[0] for g in ("PPM1D", "USP7")}
GB2 = bool(act and max(cs[g] for g in act) >= COS_MIN)
gap = A["MDM2"]["percentile"] - H["MDM2"]["percentile"]
GB3 = bool((not H["MDM2"]["active"]) or gap >= PCT_GAP)
decision = "NO-GO" if not GB1 else ("GO" if (GB2 and GB3) else "CONDITIONAL" if (GB2 and not GB3) else "UNSPECIFIED (GB1 pass, GB2 fail; plan defines no label)")
pf = lambda b: "PASS" if b else "FAIL"

L = ["# Route B gate report", "",
     f"Generated {datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')}. Plan: 07_RouteB_Gate_Plan.md (not edited). Seed {SEED}, null sets B={NULL_B} per guide-count.", "",
     "## Method as run", "",
     f"- Negative controls: label `{NC_LABEL}` in {GENE_COL}. Guides: " + "; ".join(f"{l} {n}" for l, n, _, _ in ncinfo) + ". HeLa also carries 100 `negCtrl` guides; not used (kept one label, same in both lines).",
     "- Guide counts per gate gene: " + "; ".join(f"{l}: {d}" for l, _, d, _ in ncinfo) + ".",
     "- The guide-level files hold one median-merged row per guide, with no per-guide replicate wells. So the stated fallback was used: guides are the replicates of the gene, null = random sets of NC guides of the same size as the gene's guide set (A549: 4; HeLa MDM2 has 5 guides in the file, TP53 6, so those use size 5 and 6 nulls). All guides in the file for a gene are used.",
     "- mAP: each guide of the set is a query, cosine similarity, positives = other guides of the set, negatives = all NC guides (null: all NC guides not in the random set). AP averaged over queries. p = (1 + #null >= obs) / (1 + B). Percentile = 100 x fraction of the null below observed (ties half). Active = p <= 0.01. With B=10000 the smallest possible p is 0.0001.",
     "- Consensus profile = mean of the gene's guide profiles (features as supplied, feature-selected, normalized). Each line uses its own feature set.",
     "- Only NC guides and MDM2, PPM1D, TP53, CDKN1A, USP7 rows were retained at load time; scoring code asserts the gene is in this set. No other gene was scored or ranked. (CDKN1A and TP53 are reported only; they are outside GB1 to GB3.)", "",
     "## Activity", "", T.round(5).to_markdown(index=False) if False else T.round(5).to_csv(index=False, sep="|"), "",
     "## Cosines between consensus profiles", "", C.round(4).to_csv(index=False, sep="|"), "",
     "## Rules", "",
     f"- GB1 (A549 MDM2 p <= {P_ACTIVE} and PPM1D or USP7 p <= {P_ACTIVE}): MDM2 p={A['MDM2']['p']:.5f}, PPM1D p={A['PPM1D']['p']:.5f}, USP7 p={A['USP7']['p']:.5f}; active partners: {act or 'none'}. **{pf(GB1)}**",
     f"- GB2 (A549 cosine of MDM2 with an active partner >= {COS_MIN}): MDM2-PPM1D {cs['PPM1D']:.4f}, MDM2-USP7 {cs['USP7']:.4f}; rule evaluated on active partners only ({act or 'none'}), max taken if both active. **{pf(GB2)}**",
     f"- GB3 (HeLa MDM2 not active, or percentile gap >= {PCT_GAP}): A549 MDM2 percentile {A['MDM2']['percentile']:.2f}, HeLa {H['MDM2']['percentile']:.2f}, gap {gap:.2f}; HeLa MDM2 p={H['MDM2']['p']:.5f} (active={H['MDM2']['active']}). **{pf(GB3)}**",
     f"- GB4 (report only): TP53 A549 mAP {A['TP53']['mAP']:.4f} p={A['TP53']['p']:.5f}; HeLa mAP {H['TP53']['mAP']:.4f} p={H['TP53']['p']:.5f}.", "",
     f"## Decision: **{decision}**", "",
     "Caveats: the thresholds are the plan's assumptions. Gene-level aggregated files were used only for the cosine cross-check. HeLa has extra guides for some genes, so its nulls differ in set size.", ""]
open(os.path.join(OUT, "gate_report.md"), "w").write("\n".join(L))
open(os.path.join(OUT, "provenance.txt"), "w").write("\n".join(
    [f"date_utc {datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')}", f"seed {SEED}", f"null_B {NULL_B}",
     f"python {platform.python_version()} numpy {np.__version__} pandas {pd.__version__} scipy {scipy.__version__}",
     "source https://cellpainting-gallery.s3.amazonaws.com/cpg0021-periscope/broad/workspace/profiles/ (A549 CP186, HeLa DMEM)",
     "files: name bytes sha256"] + [f"{n} {s} {h}" for n, s, h in prov] + [f"cmd python3 -I routeB_gate.py {DATA} {OUT}"]) + "\n")
print(decision)
