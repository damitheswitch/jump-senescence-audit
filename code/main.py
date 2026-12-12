"""Main (unblinded) analysis T2.1 to T2.6 exactly as in 03_Preregistration.md (Main analysis + Deviations).
Usage: python3 main.py [workdir]   Outputs go to <workdir>/out ; copy to results/main afterwards.
Axes: primary (frozen, never refit), S1 (refit, 4 count-proxy features removed), S2 (hand-picked),
plus the count-only ranking as its own row."""
import sys, os, time, json, hashlib, platform, datetime, math
import numpy as np
import pandas as pd
import pyarrow, pyarrow.parquet as pq
import sklearn, scipy
from scipy.stats import spearmanr, rankdata

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import slam_common as sc

T0 = time.time()
ROOT = "/mnt/project-files/Ageing Research Project/JUMP_Senescence_Morphology"
META = ROOT + "/meta/jump_metadata"
GATE = ROOT + "/results/gate"
PQ = "/tmp/claude-0/-home-user/569e1dae-bb02-5021-ae58-4f2b974d9a3d/scratchpad/jump_profiles/all_v1.0b_featselect.parquet"
W = sys.argv[1] if len(sys.argv) > 1 else "/tmp/claude-0/-home-user/569e1dae-bb02-5021-ae58-4f2b974d9a3d/scratchpad/main_work"
OUT = W + "/out"
os.makedirs(OUT, exist_ok=True)
EXPECT_PQ = "b46fe912de28128d13c7ab2b2ff68cc0c80fd1b41941a7e7520e51c0ac8f965c"
EXPECT_AXIS = "d1b153ef27217b78e85cae501cb3d171463bc0e2d8ea7fbd45bd1ef1862730b0"
S1_DROP = ["Cells_Children_Cytoplasm_Count", "Cells_Parent_CellsIncludingEdges",
           "Nuclei_Children_Cytoplasm_Count", "Nuclei_Parent_NucleiIncludingEdges"]
H1_GENES = ["CDKN1A", "CDKN2A", "CDKN1B", "TP53"]
CRISPR_DESC = ["CDKN2A", "TP53", "RB1", "MDM2", "TP53BP1"]
AXES = ["primary", "S1", "S2", "count_only"]
AXLAB = {"primary": "primary (frozen)", "S1": "S1 (no count proxies)", "S2": "S2 (hand-picked)", "count_only": "count-only (low count)"}
N_BOOT = 2000
BOOT_SEED = 20261201


def log(*a):
    print(f"[{time.time() - T0:7.1f}s]", *a, flush=True)


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(1 << 24), b""):
            h.update(blk)
    return h.hexdigest()


def f3(x, nd=3):
    if x is None or (isinstance(x, (float, np.floating)) and not np.isfinite(x)):
        return "NA"
    if isinstance(x, (float, np.floating)):
        return f"{x:.{nd}f}"
    return str(x)


def mdtable(df, nd=3):
    head = "| " + " | ".join(map(str, df.columns)) + " |"
    sep = "|" + "|".join("---" for _ in df.columns) + "|"
    rows = ["| " + " | ".join(f3(v, nd) for v in r) + " |" for r in df.itertuples(index=False, name=None)]
    return "\n".join([head, sep] + rows)


# ------------------------------------------------------------ 1. integrity checks
SHA_PQ = sha(PQ); SHA_AX = sha(GATE + "/final_axis_coefficients.tsv")
log("parquet sha256", SHA_PQ, "axis sha256", SHA_AX)
assert SHA_PQ == EXPECT_PQ, "profile sha256 mismatch"
assert SHA_AX == EXPECT_AXIS, "frozen axis sha256 mismatch"

pf = pq.ParquetFile(PQ)
names = pf.schema_arrow.names
FEATS = [n for n in names if not n.startswith("Metadata_")]
assert len(FEATS) == 614
axdf = pd.read_csv(GATE + "/final_axis_coefficients.tsv", sep="\t")
assert axdf["feature"].tolist() == FEATS
ax_meta = json.load(open(GATE + "/final_axis_meta.json"))
COEF_P = axdf["coef_raw_units"].values.astype(np.float32)
ICPT_P = float(ax_meta["intercept_raw_units"])

# ------------------------------------------------------------ 2. S2 definition, written BEFORE any gene scoring
S2_AREA, S2_DNA = "Cytoplasm_AreaShape_Perimeter", "Cells_Intensity_MedianIntensity_DNA"
exact = {"Cells_AreaShape_Area": "Cells_AreaShape_Area" in FEATS,
         "Nuclei_Intensity_IntegratedIntensity_DNA": "Nuclei_Intensity_IntegratedIntensity_DNA" in FEATS}
assert S2_AREA in FEATS and S2_DNA in FEATS
s2def = dict(
    definition="S2 = z(area feature) - z(DNA intensity feature); z = (x - mean)/sd over all 946,431 wells of the profile file; then per-plate re-centring on negative controls as for every axis",
    area_feature=S2_AREA, dna_intensity_feature=S2_DNA,
    exact_features_requested_in_614=exact,
    reason="Neither requested feature is among the 614 selected features (no *_AreaShape_Area, no Nuclei_Intensity_IntegratedIntensity_DNA). Nearest available: cell-size proxy = Cytoplasm_AreaShape_Perimeter (perimeter of the cytoplasm object, scales with cell size; Cells/Nuclei area features absent), DNA intensity = Cells_Intensity_MedianIntensity_DNA (median DNA-channel intensity of the cell object; the only cell/nucleus-level mean or median DNA intensity in the 614). Chosen from feature names only, before any gene was scored.",
    written_before_gene_scoring=True,
)
json.dump(s2def, open(OUT + "/s2_features.json", "w"), indent=1)
log("S2 features (written before gene scoring):", S2_AREA, "|", S2_DNA, "| exact requested present:", exact)

# ------------------------------------------------------------ 3. metadata
m = pq.read_table(PQ, columns=["Metadata_Source", "Metadata_Plate", "Metadata_Well", "Metadata_JCP2022"]).to_pandas()
m["row"] = np.arange(len(m))
pl = pd.read_csv(META + "/plate.csv.gz")[["Metadata_Source", "Metadata_Plate", "Metadata_PlateType"]]
m = m.merge(pl, on=["Metadata_Source", "Metadata_Plate"], how="left")
assert m["Metadata_PlateType"].notna().all() and m["row"].is_monotonic_increasing
N_ALL = len(m)
log("wells in file", N_ALL)

# --- gate-identical subset, used ONLY to reproduce the plate/DMSO ordering for the S1 fit
j, pt = m["Metadata_JCP2022"].values, m["Metadata_PlateType"].values
poscon_ids = list(sc.POSCON8.values())
comp = np.isin(pt, ["COMPOUND", "TARGET2"]) & (j != "JCP2022_999999")
orf_c = (pt == "ORF") & np.isin(j, list(sc.ORF_NEG) + poscon_ids)
cri_c = (pt == "CRISPR") & np.isin(j, list(sc.CRISPR_NEG) + poscon_ids)
gsel = np.flatnonzero(comp | orf_c | cri_c)
mg = pd.DataFrame({"plate": m["Metadata_Source"].values[gsel] + "|" + m["Metadata_Plate"].values[gsel],
                   "jcp": j[gsel], "ptype": pt[gsel]})
mg = sc.add_control_flags(mg)
order = sc.plate_dmso_order(mg)
pos_ids = [i for _, i, _ in sc.POSITIVES]
posG = np.flatnonzero(mg["jcp"].isin(pos_ids).values & (mg["ptype"].values == "COMPOUND"))
negG = sc.sample_negatives(order, mg, posG)
assert len(posG) == ax_meta["n_train_pos"] and len(negG) == ax_meta["n_train_neg"], (len(posG), len(negG))
fit_idx_full = np.concatenate([gsel[posG], gsel[negG]])
fit_y = np.r_[np.ones(len(posG), int), np.zeros(len(negG), int)]
fit_groups = (m["Metadata_Source"].values[fit_idx_full] + "|" + m["Metadata_Plate"].values[fit_idx_full])
log("training set reproduced: pos", len(posG), "neg", len(negG), "(matches frozen axis meta)")

# --- full meta
meta = pd.DataFrame({
    "plate": m["Metadata_Source"] + "|" + m["Metadata_Plate"], "jcp": m["Metadata_JCP2022"],
    "ptype": m["Metadata_PlateType"], "source": m["Metadata_Source"],
    "well": m["Metadata_Well"], "plate_id": m["Metadata_Plate"]})
cc = pd.read_csv(META + "/all_cell_counts.csv.gz")
meta = meta.merge(cc.drop_duplicates(["Metadata_Plate", "Metadata_Well"]).rename(
    columns={"Metadata_Plate": "plate_id", "Metadata_Well": "well"}), on=["plate_id", "well"], how="left")
assert len(meta) == N_ALL
cc_match = float(meta["Metadata_Count_Cells"].notna().mean())
meta["logcount"] = np.log(meta["Metadata_Count_Cells"].where(meta["Metadata_Count_Cells"] > 0))
meta = sc.add_control_flags(meta)
log("cell count match fraction", cc_match)

# --- reagent universes
orf_ref = pd.read_csv(META + "/orf.csv.gz")
orf_ref = orf_ref[orf_ref["Metadata_pert_type"] == "trt"][["Metadata_JCP2022", "Metadata_Symbol"]].rename(
    columns={"Metadata_JCP2022": "jcp", "Metadata_Symbol": "symbol"})
cr_ref = pd.read_csv(META + "/crispr.csv.gz")
cr_ref = cr_ref[~cr_ref["Metadata_JCP2022"].isin(sc.CRISPR_NEG) & (cr_ref["Metadata_JCP2022"] != "JCP2022_805264")]
cr_ref = cr_ref[["Metadata_JCP2022", "Metadata_Symbol"]].rename(columns={"Metadata_JCP2022": "jcp", "Metadata_Symbol": "symbol"})
log("ORF trt reagents in metadata", len(orf_ref), "CRISPR trt reagents", len(cr_ref))

# ------------------------------------------------------------ 4. features and axes
log("reading all features")
X = sc.read_feature_rows(PQ, np.arange(N_ALL), FEATS)
n_nan = int(np.isnan(X).sum())
if n_nan:
    X = np.nan_to_num(X, nan=0.0)
log("X", X.shape, "NaNs replaced by 0:", n_nan)

raw = {}
raw["primary"] = (X @ COEF_P).astype(np.float64) + ICPT_P

# S1: exact gate procedure, 4 features removed
keep = np.array([f not in S1_DROP for f in FEATS])
assert keep.sum() == 610
Xfit = X[fit_idx_full][:, keep]
log("fitting S1 on", Xfit.shape)
ax1 = sc.fit_axis(Xfit, fit_y, fit_groups)
coef1 = np.zeros(len(FEATS), np.float32); coef1[keep] = ax1.coef_raw
raw["S1"] = (X @ coef1).astype(np.float64) + ax1.intercept_raw
log("S1 C =", ax1.C, "inner CV AUC by C", ax1.cv_auc)
pd.DataFrame({"feature": FEATS, "dropped": ~keep, "coef_raw_units": coef1.astype(float)}).to_csv(
    OUT + "/s1_axis_coefficients.tsv", sep="\t", index=False)

# S2
ia, idn = FEATS.index(S2_AREA), FEATS.index(S2_DNA)
za = (X[:, ia].astype(np.float64) - X[:, ia].mean()) / X[:, ia].std()
zd = (X[:, idn].astype(np.float64) - X[:, idn].mean()) / X[:, idn].std()
raw["S2"] = za - zd
del Xfit

# training-fit sanity (no refit of primary): AUC of frozen axis in-sample
from sklearn.metrics import roc_auc_score
auc_p = roc_auc_score(fit_y, raw["primary"][fit_idx_full])
log("frozen primary axis in-sample AUC on its training wells (sanity):", auc_p)

pc, neg = meta["pc"].values, meta["negctrl"].values
S = {a: sc.recentre(raw[a], pc, neg) for a in ["primary", "S1", "S2"]}
lcz = sc.recentre(meta["logcount"].values, pc, neg)
S["count_only"] = -lcz   # high = low count
meta["lcz"] = lcz
for a in AXES:
    meta["w_" + a] = S[a]
del X
log("scored all wells; NaN fraction per axis", {a: float(np.isnan(S[a]).mean()) for a in AXES})

# ------------------------------------------------------------ 5. reagent and gene scores
cellage = pd.read_csv(ROOT + "/meta/cellage_genes.tsv", sep="\t")
ca = dict(zip(cellage["gene_symbol"], cellage["senescence_effect"]))


def reagent_table(ref, ptypes):
    w = meta[meta["ptype"].isin(ptypes) & meta["jcp"].isin(ref["jcp"])]
    g = w.groupby("jcp")
    t = pd.DataFrame({"n_wells": g.size(), "n_plates": g["plate"].nunique()})
    for a in AXES:
        t[a] = g["w_" + a].median()
    t = t.reset_index().merge(ref, on="jcp", how="left")
    return t


orf_r = reagent_table(orf_ref, ["ORF"])
cr_r = reagent_table(cr_ref, ["CRISPR"])
log("ORF reagents scored", len(orf_r), "CRISPR reagents scored", len(cr_r))


def gene_table(r):
    r = r[r["symbol"].notna()]
    g = r.groupby("symbol")
    t = pd.DataFrame({"n_reagents": g.size(), "n_wells": g["n_wells"].sum()})
    for a in AXES:
        t[a] = g[a].median()
    t = t.reset_index()
    t["cellage"] = t["symbol"].map(ca).fillna("none")
    return t


orf_g = gene_table(orf_r)
cr_g = gene_table(cr_r)
log("ORF genes", len(orf_g), "CRISPR genes", len(cr_g))

# ------------------------------------------------------------ 6. H1
def h1_rows(r, genes, modality, passrule):
    rows = []
    N = {a: int(np.isfinite(r[a]).sum()) for a in AXES}
    for a in AXES:
        rk = pd.Series(np.where(np.isfinite(r[a]), rankdata(-r[a].fillna(-np.inf).values, method="min"), np.nan), index=r.index)
        thr = math.ceil(0.05 * N[a])
        for gname in genes:
            for _, x in r[r["symbol"] == gname].iterrows():
                k = rk[x.name]
                rows.append(dict(modality=modality, axis=a, gene=gname, reagent=x["jcp"], score=x[a], rank=k, n_reagents=N[a],
                                 top_pct=100 * k / N[a], in_top5=bool(k <= thr)))
    return pd.DataFrame(rows)


h1_orf = h1_rows(orf_r, H1_GENES, "ORF", None)
h1_cr = h1_rows(cr_r, CRISPR_DESC, "CRISPR", None)
for _d in (h1_orf, h1_cr):
    _d["rank"] = _d["rank"].astype(int)
h1 = pd.concat([h1_orf, h1_cr], ignore_index=True)
h1_verdict = {}
for a in AXES:
    t = h1_orf[h1_orf["axis"] == a]
    best = t.groupby("gene")["in_top5"].any()
    n_pass = int(best.reindex(H1_GENES).sum())
    h1_verdict[a] = dict(n_genes_in_top5=n_pass, genes=[g for g in H1_GENES if best.get(g, False)], H1_pass=n_pass >= 3, F1=n_pass < 3)
log("H1", h1_verdict)

# ------------------------------------------------------------ 7. H2 and H3
def h2_modality(g, modality, effect):
    """g: gene table. Rank on the full gene ranking, then remove the 4 H1 genes from both groups."""
    excl = g["symbol"].isin(H1_GENES).values
    hit = (g["cellage"] == effect).values
    res, flags = {}, {}
    for a in AXES:
        top = sc.top_flags(g[a].values, 0.05)
        keepm = ~excl & np.isfinite(g[a].values)
        res[a] = dict(modality=modality, axis=a, effect=effect, n_genes_ranked=int(np.isfinite(g[a].values).sum()),
                      n_top=int(top.sum()), n_excluded_H1_in_top=int((top & excl).sum()),
                      n_celllage_in_background=int(hit[keepm].sum()), n_background=int(keepm.sum()),
                      **sc.fisher_enrichment(top[keepm], hit[keepm]))
        flags[a] = top
    return res, flags, excl, hit


H2, FLAGS = {}, {}
for modality, g, eff in (("ORF", orf_g, "Induces"), ("CRISPR", cr_g, "Inhibits")):
    r, fl, excl, hit = h2_modality(g, modality, eff)
    H2[modality] = r; FLAGS[modality] = (fl, excl, hit, g)

h3_rows = []
for modality in ("ORF", "CRISPR"):
    fl, excl, hit, g = FLAGS[modality]
    ok = ~excl & np.isfinite(g["primary"].values) & np.isfinite(g["count_only"].values) & np.isfinite(g["S1"].values) & np.isfinite(g["S2"].values)
    for a in ["primary", "S1", "S2"]:
        d = sc.boot_logor_diff(fl[a][ok], fl["count_only"][ok], hit[ok], n_boot=N_BOOT, seed=BOOT_SEED)
        h3_rows.append(dict(modality=modality, axis=a, n_genes=int(ok.sum()),
                            logOR_axis=sc.log_or_haldane(fl[a][ok], hit[ok]),
                            logOR_count=sc.log_or_haldane(fl["count_only"][ok], hit[ok]),
                            diff=d["diff"], ci_lo=d["lo"], ci_hi=d["hi"], frac_boot_le0=d["frac_le0"],
                            F3=bool(d["lo"] <= 0)))
    log("H3 done", modality)
h3 = pd.DataFrame(h3_rows)
h2 = pd.DataFrame([v for mo in H2.values() for v in mo.values()])
h2["F2"] = np.where((h2["modality"] == "ORF"), h2["ci_lo"] <= 1, np.nan)

# ------------------------------------------------------------ 8. split-half ORF replication
orf_w = meta[meta["ptype"].eq("ORF") & meta["jcp"].isin(orf_ref["jcp"])][["jcp", "plate"] + ["w_" + a for a in AXES]]
orf_w = orf_w.merge(orf_ref, on="jcp")
orf_w = orf_w[orf_w["symbol"].notna()]
plates = np.array(sorted(orf_w["plate"].unique()))
rep_rows = []
for k in range(20):
    rng = np.random.default_rng(BOOT_SEED + k)
    half = set(rng.permutation(plates)[: len(plates) // 2])
    orf_w["h"] = orf_w["plate"].isin(half)
    res = {}
    for a in AXES:
        gs = []
        for hv in (True, False):
            sub = orf_w[orf_w["h"] == hv]
            rs = sub.groupby(["symbol", "jcp"])["w_" + a].median().groupby("symbol").median()
            gs.append(rs)
        both = pd.concat(gs, axis=1, join="inner").dropna()
        res[a] = (float(spearmanr(both.iloc[:, 0], both.iloc[:, 1])[0]), len(both))
    for a in AXES:
        rep_rows.append(dict(split=k, seeded_primary_split=(k == 0), axis=a, spearman_rho=res[a][0], n_genes=res[a][1],
                             n_plates_half_A=len(half), n_plates_half_B=len(plates) - len(half)))
rep = pd.DataFrame(rep_rows)
log("replication", rep[rep.split == 0][["axis", "spearman_rho", "n_genes"]].to_dict("records"))

# ------------------------------------------------------------ 9. compound map
cw = meta[meta["ptype"].isin(["COMPOUND", "TARGET2"]) & ~meta["dmso"] & (meta["jcp"] != "JCP2022_999999")]
g = cw.groupby("jcp")
comp_t = pd.DataFrame({"n_wells": g.size(), "n_plates": g["plate"].nunique(), "n_sources": g["source"].nunique()})
for a in AXES:
    comp_t[a] = g["w_" + a].median()
comp_t = comp_t[comp_t["n_wells"] >= 3].reset_index()
cmpd = pd.read_csv(META + "/compound.csv.gz", usecols=["Metadata_JCP2022", "Metadata_InChIKey"])
ann = pd.read_csv(META + "/compound_rephub_annot_full.csv.gz")
ann = ann.assign(_h=ann["moa"].notna()).sort_values("_h", ascending=False).drop_duplicates("InChIKey")[
    ["InChIKey", "pert_iname", "moa", "target", "clinical_phase"]]
cmpd = cmpd.merge(ann, left_on="Metadata_InChIKey", right_on="InChIKey", how="left").drop_duplicates("Metadata_JCP2022")
comp_t = comp_t.merge(cmpd.rename(columns={"Metadata_JCP2022": "jcp"})[["jcp", "pert_iname", "moa", "target", "clinical_phase"]], on="jcp", how="left")
role = {i: "train_positive" for _, i, _ in sc.POSITIVES}
role.update({i: "mitotic_comparator" for _, i, _ in sc.COMPARATORS})
role.update({i: "poscon8" for i in sc.POSCON8.values()})
comp_t["role"] = comp_t["jcp"].map(role).fillna("")
for a in AXES:
    rk_pool = comp_t[comp_t["role"] != "poscon8"][a]
    comp_t["rank_" + a] = rk_pool.rank(ascending=False, method="min").astype("Int64")
comp_t = comp_t.sort_values("rank_primary")
log("compounds with >=3 wells", len(comp_t))

# ------------------------------------------------------------ 10. correlations
def corr(g):
    ok = g[["primary", "S1", "S2", "count_only"]].dropna()
    c = {"n": len(ok)}
    for a, b in (("primary", "S1"), ("primary", "count_only"), ("primary", "S2"), ("S1", "count_only"), ("S2", "count_only")):
        c[f"{a}_vs_{b}"] = float(spearmanr(ok[a], ok[b])[0])
    return c


cor_rows = [dict(level="ORF gene", **corr(orf_g)), dict(level="CRISPR gene", **corr(cr_g)),
            dict(level="compound", **corr(comp_t[comp_t["role"] != "poscon8"]))]
cor = pd.DataFrame(cor_rows)

# ------------------------------------------------------------ 11. outputs
def gene_out(g, modality):
    t = g.copy()
    for a in AXES:
        t["rank_" + a] = t[a].rank(ascending=False, method="min").astype("Int64")
    t["is_H1_gene"] = t["symbol"].isin(H1_GENES)
    return t.sort_values("rank_primary")


orf_out, cr_out = gene_out(orf_g, "ORF"), gene_out(cr_g, "CRISPR")
orf_out.to_csv(OUT + "/orf_gene_scores.tsv", sep="\t", index=False)
cr_out.to_csv(OUT + "/crispr_gene_scores.tsv", sep="\t", index=False)
orf_r.to_csv(OUT + "/orf_reagent_scores.tsv", sep="\t", index=False)
cr_r.to_csv(OUT + "/crispr_reagent_scores.tsv", sep="\t", index=False)
comp_t.to_csv(OUT + "/compound_scores.tsv", sep="\t", index=False)
h1.to_csv(OUT + "/h1.tsv", sep="\t", index=False)
h2.to_csv(OUT + "/h2.tsv", sep="\t", index=False)
h3.to_csv(OUT + "/h3.tsv", sep="\t", index=False)
rep.to_csv(OUT + "/replication.tsv", sep="\t", index=False)
cor.to_csv(OUT + "/correlations.tsv", sep="\t", index=False)

L = []
A = L.append
A("# Main analysis report: SLAM (arrest morphology shared with senescence inducers)\n")
A("Generated by `code/main.py`; every number below is read from the script output tables in this folder. The phenotype is called arrest morphology shared with senescence inducers; no specificity to senescence over other arrest is claimed (G2 passed narrowly, mitotic inhibitors score high). Direction: higher score = more like the inducers. Reagent score = median of well scores; ORF and CRISPR ranked separately; control reagents excluded.\n")
A(f"Axes: primary = frozen gate axis (sha256 {SHA_AX[:16]}..., never refit); S1 = refit with the exact gate procedure without {', '.join(S1_DROP)} (C = {ax1.C}, inner CV AUC by C {', '.join(f'{k}: {v:.3f}' for k, v in ax1.cv_auc.items())}); S2 = z({S2_AREA}) - z({S2_DNA}) (the two features named in the preregistration are not among the 614, nearest chosen before scoring, see s2_features.json); count-only = ranking by low plate-recentred log cell count.\n")
A(f"Reagents scored: ORF {len(orf_r)} ({len(orf_g)} genes), CRISPR {len(cr_r)} ({len(cr_g)} genes).\n")

A("## H1 (ORF): do CDKN1A, CDKN2A, CDKN1B, TP53 rank in the top 5% of ORF reagents?\n")
A("Rule: at least 3 of the 4 genes have an ORF reagent in the top 5% (best reagent counts for CDKN1A). Rank 1 = highest score; top% = 100 x rank / N. F1 = fewer than 3.\n")
t = h1_orf.copy(); t["axis"] = t["axis"].map(AXLAB)
A(mdtable(t[["axis", "gene", "reagent", "score", "rank", "n_reagents", "top_pct", "in_top5"]]))
A("\nVerdict per axis:\n")
A(mdtable(pd.DataFrame([dict(axis=AXLAB[a], genes_in_top5=v["n_genes_in_top5"], which=", ".join(v["genes"]) or "none",
                             H1="PASS" if v["H1_pass"] else "FAIL", F1="triggered" if v["F1"] else "not triggered") for a, v in h1_verdict.items()])))
A("\nCRISPR descriptive ranks (higher score = more inducer-like when the gene is knocked out; no pass rule):\n")
t = h1_cr.copy(); t["axis"] = t["axis"].map(AXLAB)
A(mdtable(t[["axis", "gene", "reagent", "score", "rank", "n_reagents", "top_pct", "in_top5"]]))

A("\n## H2: CellAge enrichment in the top 5% of genes\n")
A("One score per gene = median over that gene's reagents. Top 5% = top ceil(0.05 x genes) by gene score; the 4 H1 genes (CDKN1A, CDKN2A, CDKN1B, TP53) and controls are removed from both groups; other genes kept. ORF: CellAge Induces; CRISPR: CellAge Inhibits. One-sided Fisher exact test; OR = sample odds ratio (Haldane 0.5 if a cell is 0), interval = 95% conditional exact (Woolf interval in h2.tsv). F2 = ORF interval includes 1.\n")
for mod in ("ORF", "CRISPR"):
    t = h2[h2["modality"] == mod].copy(); t["axis"] = t["axis"].map(AXLAB)
    t["result"] = np.where(t["ci_lo"] > 1, "enriched (interval excludes 1)", "interval includes 1")
    if mod == "ORF":
        t["F2"] = np.where(t["F2"] == 1, "triggered", "not triggered")
    A(f"\n**{mod} ({t['effect'].iloc[0]})**\n")
    cols = ["axis", "n_top", "a", "b", "c", "d", "odds_ratio", "ci_lo", "ci_hi", "p_greater", "result"] + (["F2"] if mod == "ORF" else [])
    A(mdtable(t[cols], 4))
A("\nColumns a, b, c, d: top-and-CellAge, top-not-CellAge, rest-and-CellAge, rest-not-CellAge (H1 genes removed).\n")

A("## H3: is the axis enrichment larger than the count-only enrichment?\n")
A(f"Difference of log odds ratios (axis minus count-only ranking; Haldane 0.5 in all cells), {N_BOOT} gene-level bootstrap resamples (seed {BOOT_SEED}), same resampled genes for both rankings, top-5% flags fixed at the observed ones, 95% percentile interval. F3 = interval includes or lies below 0.\n")
t = h3.copy(); t["axis"] = t["axis"].map(AXLAB)
t["F3"] = np.where(t["F3"], "triggered", "not triggered")
A(mdtable(t[["modality", "axis", "n_genes", "logOR_axis", "logOR_count", "diff", "ci_lo", "ci_hi", "F3"]]))

A("\n## ORF split-half replication (descriptive)\n")
A("ORF plates split at random into two halves (seed 20261201 for the primary split; 19 further seeds 20261202 to 20261220 shown as range). Gene score per half = median over reagents of the median of that reagent's wells on that half's plates; Spearman rho across genes present in both halves.\n")
rs = rep.groupby("axis").agg(rho_seeded=("spearman_rho", "first"), n_genes=("n_genes", "first"), rho_mean_20=("spearman_rho", "mean"),
                              rho_min_20=("spearman_rho", "min"), rho_max_20=("spearman_rho", "max")).reindex(AXES).reset_index()
rs["axis"] = rs["axis"].map(AXLAB)
A(mdtable(rs))

A("\n## Correlations between gene scores (Spearman)\n")
A(mdtable(cor))

A("\n## Top 30 ORF genes, primary axis\n")
t = orf_out.head(30)[["symbol", "primary", "rank_primary", "n_reagents", "cellage", "S1", "count_only"]]
A(mdtable(t))
A("\n## Top 30 CRISPR genes, primary axis\n")
t = cr_out.head(30)[["symbol", "primary", "rank_primary", "n_reagents", "cellage", "S1", "count_only"]]
A(mdtable(t))

A("\n## Compound map (descriptive): compounds with at least 3 wells, top 50 by primary axis\n")
A(f"Compounds ranked: {int((comp_t['role'] != 'poscon8').sum())} (the 8 JUMP positive-control compounds are scored but not ranked). Rows marked train_positive were used to fit the primary axis, so their scores are in-sample.\n")
t = comp_t.head(50)[["rank_primary", "pert_iname", "jcp", "n_wells", "primary", "S1", "S2", "count_only", "moa", "role"]].copy()
A(mdtable(t))
A("\nTop 20 compounds by primary axis excluding the 13 training positives and the mitotic comparators:\n")
t = comp_t[~comp_t["role"].isin(["train_positive", "mitotic_comparator", "poscon8"])].head(20)[["rank_primary", "pert_iname", "jcp", "n_wells", "primary", "S1", "moa"]]
A(mdtable(t))
A("\nTop 30 Drug Repurposing Hub annotated compounds (name and mechanism present) by primary axis, excluding training positives and mitotic comparators:\n")
t = comp_t[comp_t["moa"].notna() & ~comp_t["role"].isin(["train_positive", "mitotic_comparator", "poscon8"])].head(30)[["rank_primary", "pert_iname", "jcp", "n_wells", "primary", "S1", "moa"]]
A(mdtable(t))
A("\nCaveat: compound-plate scores have heavy tails (primary well-score range of compound medians {:.0f} to {:.0f}), so the extreme end of the compound ranking is driven by a few plates and wells; treat the top of the list as a candidate list only.\n".format(comp_t["primary"].min(), comp_t["primary"].max()))
open(OUT + "/main_report.md", "w").write("\n".join(L) + "\n")

P = [
    "Main analysis provenance",
    f"profiles sha256: {SHA_PQ} (verified equal to the expected value)",
    f"frozen axis sha256: {SHA_AX} (verified; primary axis not refit; coefficient file features equal the 614 profile features in order)",
    f"rows in profile file: {N_ALL}; features: {len(FEATS)}; NaN feature values replaced by 0: {n_nan}; cell count merge match fraction: {cc_match:.6f}",
    f"S1 training set reproduced from the gate selection: {len(posG)} positive wells, {len(negG)} plate-matched DMSO wells (equals frozen axis meta); S1 chosen C = {ax1.C}; inner CV AUC by C = {ax1.cv_auc}",
    f"S1 dropped features: {S1_DROP}",
    f"S2 features: {S2_AREA} and {S2_DNA}; written to s2_features.json before any gene scoring",
    f"frozen primary axis in-sample AUC on its own training wells (sanity check only, no refit): {auc_p:.4f}",
    f"seeds: axis/negatives {sc.SEED}; bootstrap {BOOT_SEED}; replication splits {BOOT_SEED}..{BOOT_SEED + 19}",
    f"reagents: ORF {len(orf_r)} (genes {len(orf_g)}); CRISPR {len(cr_r)} (genes {len(cr_g)}); compounds with >=3 wells {len(comp_t)}",
    f"CellAge Build 3 genes in ORF gene set: Induces {int((orf_g.cellage == 'Induces').sum())}, Inhibits {int((orf_g.cellage == 'Inhibits').sum())}; in CRISPR gene set: Induces {int((cr_g.cellage == 'Induces').sum())}, Inhibits {int((cr_g.cellage == 'Inhibits').sum())}",
    f"python {platform.python_version()} numpy {np.__version__} pandas {pd.__version__} pyarrow {pyarrow.__version__} scikit-learn {sklearn.__version__} scipy {scipy.__version__}",
    f"date: {datetime.datetime.now().isoformat(timespec='seconds')}; run time seconds: {time.time() - T0:.0f}",
]
open(OUT + "/provenance.txt", "w").write("\n".join(P) + "\n")
json.dump(dict(h1=h1_verdict), open(OUT + "/h1_verdict.json", "w"), indent=1)
log("DONE")
