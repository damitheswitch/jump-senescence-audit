"""Feasibility gate G1a, G1b, G2, G3, G4 exactly as in 03_Preregistration.md.

Blinding: only compound-plate wells (COMPOUND, TARGET2) and, on ORF and CRISPR
plates, ONLY the negative-control reagents and the 8 compound positive controls
are ever read into memory. No ORF or CRISPR gene reagent is loaded or scored.

Usage: python3 gate.py [workdir]
Writes local outputs to <workdir>/out ; copy to results/gate afterwards.
"""
import sys, os, time, json, hashlib, platform, datetime
import numpy as np
import pandas as pd
import pyarrow, pyarrow.parquet as pq
import sklearn, scipy
from scipy.stats import spearmanr
from sklearn.linear_model import LogisticRegression

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import slam_common as sc


def _to_markdown(self, index=False, floatfmt=".3f", **kw):
    """Minimal pipe-table writer (tabulate is not installed)."""
    d = self.reset_index() if index else self
    def f(v):
        if isinstance(v, (float, np.floating)):
            return "NA" if np.isnan(v) else format(v, floatfmt)
        return str(v)
    rows = [[f(v) for v in r] for r in d.itertuples(index=False, name=None)]
    head = "| " + " | ".join(map(str, d.columns)) + " |"
    sep = "|" + "|".join("---" for _ in d.columns) + "|"
    return "\n".join([head, sep] + ["| " + " | ".join(r) + " |" for r in rows])


pd.DataFrame.to_markdown = _to_markdown

T0 = time.time()
ROOT = "/mnt/project-files/Ageing Research Project/JUMP_Senescence_Morphology"
META = ROOT + "/meta/jump_metadata"
PQ = "/tmp/claude-0/-home-user/569e1dae-bb02-5021-ae58-4f2b974d9a3d/scratchpad/jump_profiles/all_v1.0b_featselect.parquet"
W = sys.argv[1] if len(sys.argv) > 1 else "/tmp/claude-0/-home-user/569e1dae-bb02-5021-ae58-4f2b974d9a3d/scratchpad/gate_work"
OUT = W + "/out"
os.makedirs(OUT, exist_ok=True)


def log(*a):
    print(f"[{time.time() - T0:7.1f}s]", *a, flush=True)


def md(x, nd=3):
    return "NA" if x is None or (isinstance(x, float) and np.isnan(x)) else f"{x:.{nd}f}"


# ------------------------------------------------------------ provenance
log("sha256 of profile parquet")
h = hashlib.sha256()
with open(PQ, "rb") as f:
    for blk in iter(lambda: f.read(1 << 24), b""):
        h.update(blk)
SHA = h.hexdigest()
FSIZE = os.path.getsize(PQ)
log("sha256", SHA, "bytes", FSIZE)

# ------------------------------------------------------------ metadata and row selection
pf = pq.ParquetFile(PQ)
names = pf.schema_arrow.names
META_COLS = [n for n in names if n.startswith("Metadata_")]
FEATS = [n for n in names if not n.startswith("Metadata_")]
feat_txt = [l.strip() for l in open(META + "/ALL_v1.0b_featselect_614_features.txt") if l.strip()]
log("n features", len(FEATS), "metadata cols", META_COLS, "feature list matches txt:", set(feat_txt) == set(FEATS))
m = pq.read_table(PQ, columns=["Metadata_Source", "Metadata_Plate", "Metadata_Well", "Metadata_JCP2022"]).to_pandas()
m["row"] = np.arange(len(m))
pl = pd.read_csv(META + "/plate.csv.gz")[["Metadata_Source", "Metadata_Plate", "Metadata_PlateType"]]
m = m.merge(pl, on=["Metadata_Source", "Metadata_Plate"], how="left")
assert m["Metadata_PlateType"].notna().all()
assert m["row"].is_monotonic_increasing
log("total wells in file", len(m))

j, pt = m["Metadata_JCP2022"].values, m["Metadata_PlateType"].values
poscon_ids = list(sc.POSCON8.values())
comp = np.isin(pt, ["COMPOUND", "TARGET2"]) & (j != "JCP2022_999999")
orf = (pt == "ORF") & np.isin(j, list(sc.ORF_NEG) + poscon_ids)
crispr = (pt == "CRISPR") & np.isin(j, list(sc.CRISPR_NEG) + poscon_ids)
sel = comp | orf | crispr
ms = m[sel].reset_index(drop=True)
# blinding assertion: on ORF/CRISPR plates only controls are loaded
allowed = set(sc.ORF_NEG) | set(sc.CRISPR_NEG) | set(poscon_ids)
gene_plate_rows = ms[ms["Metadata_PlateType"].isin(["ORF", "CRISPR"])]
assert set(gene_plate_rows["Metadata_JCP2022"]) <= allowed
n_gene_loaded = gene_plate_rows.groupby(["Metadata_PlateType", "Metadata_JCP2022"]).size()
log("rows loaded", len(ms), "| ORF/CRISPR-plate rows loaded (controls only):", int(n_gene_loaded.sum()))

meta = pd.DataFrame({
    "plate": ms["Metadata_Source"] + "|" + ms["Metadata_Plate"],
    "jcp": ms["Metadata_JCP2022"], "ptype": ms["Metadata_PlateType"],
    "source": ms["Metadata_Source"], "well": ms["Metadata_Well"], "plate_id": ms["Metadata_Plate"],
})
# cell counts
cc = pd.read_csv(META + "/all_cell_counts.csv.gz")
n0 = len(meta)
meta = meta.merge(cc.drop_duplicates(["Metadata_Plate", "Metadata_Well"]).rename(
    columns={"Metadata_Plate": "plate_id", "Metadata_Well": "well"}), on=["plate_id", "well"], how="left")
assert len(meta) == n0
cc_match = float(meta["Metadata_Count_Cells"].notna().mean())
log("cell count match fraction", cc_match)
meta["logcount"] = np.log(meta["Metadata_Count_Cells"].where(meta["Metadata_Count_Cells"] > 0))
meta = sc.add_control_flags(meta)

log("reading features for selected rows")
X = sc.read_feature_rows(PQ, ms["row"].values, FEATS)
n_nan = int(np.isnan(X).sum())
if n_nan:
    X = np.nan_to_num(X, nan=0.0)
log("X", X.shape, X.dtype, "NaNs replaced by 0:", n_nan, "| elapsed load")
meta["lcz"] = sc.recentre(meta["logcount"].values, meta["pc"].values, meta["negctrl"].values)

order = sc.plate_dmso_order(meta)
jcp = meta["jcp"].values
by_jcp = {k: np.asarray(v) for k, v in meta.groupby("jcp").indices.items()}

# ------------------------------------------------------------ positives sanity
pos_rows, pos_idx = [], {}
dropped = []
for name, jid, cls in sc.POSITIVES:
    idx = by_jcp.get(jid, np.array([], int))
    idx = idx[meta["ptype"].values[idx] == "COMPOUND"]
    if len(idx) == 0:
        dropped.append((name, "no wells in file"))
        continue
    pos_idx[jid] = idx
    pn = sc.sample_negatives(order, meta, idx)
    pos_rows.append(dict(compound=name, jcp=jid, cls=cls, wells=len(idx),
                         plates=meta["plate"].values[idx].size and len(set(meta["plate"].values[idx])),
                         sources=",".join(sorted(set(meta["source"].values[idx]))),
                         own_plate_matched_dmso=len(pn),
                         dmso_wells_on_plates=int(np.isin(meta["pc"].values[np.flatnonzero(meta["dmso"].values)],
                                                          np.unique(meta["pc"].values[idx])).sum())))
pos_df = pd.DataFrame(pos_rows)
log("positives\n" + pos_df.to_string())
POS = [(n, i, c) for n, i, c in sc.POSITIVES if i in pos_idx]
all_pos = np.concatenate([pos_idx[i] for _, i, _ in POS])
id2name = {i: n for n, i, _ in sc.POSITIVES + sc.COMPARATORS}
n_pos_total = len(all_pos)
n_plates_total = len(set(meta["plate"].values[all_pos]))
final_neg_all = sc.sample_negatives(order, meta, all_pos)

# ------------------------------------------------------------ activity and G2 matching (before LOCO so folds score matched sets)
log("activity (distance from plate DMSO centroid)")
cm = np.flatnonzero(np.isin(meta["ptype"].values, ["COMPOUND", "TARGET2"]) & ~meta["dmso"].values)
dm = np.flatnonzero(meta["dmso"].values)
cent = pd.DataFrame(X[dm]).groupby(meta["pc"].values[dm]).mean()
dist = np.full(len(meta), np.nan)
has_c = np.isin(meta["pc"].values[cm], cent.index.values)
cmv = cm[has_c]
for s in range(0, len(cmv), 100000):
    ii = cmv[s:s + 100000]
    C = cent.loc[meta["pc"].values[ii]].values.astype(np.float32)
    dist[ii] = np.sqrt(((X[ii] - C) ** 2).sum(1))
meta["dist"] = dist
cdf = meta.iloc[cmv].groupby("jcp").agg(n_wells=("dist", "size"), activity=("dist", "median"))
cmpd = pd.read_csv(META + "/compound.csv.gz", usecols=["Metadata_JCP2022", "Metadata_InChIKey"])
ann = pd.read_csv(META + "/compound_rephub_annot_full.csv.gz")
ann = ann[ann["moa"].notna()].drop_duplicates("InChIKey")[["InChIKey", "pert_iname", "moa", "target"]]
cmpd = cmpd.merge(ann, left_on="Metadata_InChIKey", right_on="InChIKey", how="left").drop_duplicates("Metadata_JCP2022")
cdf = cdf.join(cmpd.set_index("Metadata_JCP2022")[["pert_iname", "moa", "target"]])
excluded = {i for _, i, _ in sc.POSITIVES} | {i for _, i, _ in sc.COMPARATORS} | {sc.DMSO_ID}
pool = cdf[(cdf["n_wells"] >= 3) & cdf["moa"].notna() & ~cdf.index.isin(excluded)].copy()
log("non-inducer pool size", len(pool), "of", len(cdf), "compounds with distance")
hits = pd.read_csv(META + "/senescence_inducer_hits.csv")
n_pool_in_hits = int(pool.index.isin(set(hits["JCP2022"])).sum()) if "JCP2022" in hits.columns else None

ind_act = {i: float(np.nanmedian(meta["dist"].values[pos_idx[i]])) for _, i, _ in POS}
rng = np.random.default_rng(sc.SEED)
match = {}
remaining = pool.sort_index().copy()
for k in rng.permutation(len(POS)):
    _, jid, _ = POS[k]
    d = (remaining["activity"] - ind_act[jid]).abs().to_numpy()
    take = np.argsort(d, kind="mergesort")[:10]
    match[jid] = remaining.index[take].tolist()
    remaining = remaining.drop(remaining.index[take])
matched_all = [c for v in match.values() for c in v]
assert len(set(matched_all)) == len(matched_all)

# ------------------------------------------------------------ G1a: leave-one-compound-out
log("G1a LOCO")
loco_rows, g2_rows = [], []
heldout_store = []   # for G4
for name, jid, cls in POS:
    tr = np.concatenate([pos_idx[i] for _, i, _ in POS if i != jid])
    te = pos_idx[jid]
    ax, idx, tneg = sc.fit_fold(X, meta, order, tr, test_idx=te)
    assert not np.isin(te, idx).any()
    ref = sc.reference_dmso(meta, te, tneg)
    assert not np.isin(ref, idx).any()
    s = sc.score_rows(ax, X, meta)
    st, sr = s[te], s[ref]
    p95 = float(np.nanpercentile(sr, 95)) if np.isfinite(sr).sum() else np.nan
    med = float(np.nanmedian(st))
    loco_rows.append(dict(cls=cls, compound=name, jcp=jid, n_wells=len(te), n_plates=len(set(meta["plate"].values[te])),
                          n_train_pos=len(tr), n_train_neg=len(tneg), n_ref_dmso=int(np.isfinite(sr).sum()),
                          C=ax.C, inner_cv_auc=ax.cv_auc[ax.C], median_well_score=med, p95_ref=p95,
                          frac_wells_above_p95=float(np.nanmean(st > p95)) if np.isfinite(p95) else np.nan,
                          well_vs_ref_auc=sc.auc_from_scores(st, sr), pass_g1a=bool(med > p95)))
    # G2 pieces: perturbation scores under THIS fold's model
    g2_rows.append(dict(kind="inducer", inducer=name, jcp=jid, activity=ind_act[jid], score=med,
                        n_wells=len(te), name=name, moa=""))
    for c in match[jid]:
        sw = s[by_jcp[c]]
        g2_rows.append(dict(kind="matched_noninducer", inducer=name, jcp=c, activity=float(pool.loc[c, "activity"]),
                            score=float(np.nanmedian(sw)), n_wells=len(sw), name=pool.loc[c, "pert_iname"],
                            moa=pool.loc[c, "moa"]))
    # G4 pieces
    cnt_tr = meta["lcz"].values[idx]; ok = np.isfinite(cnt_tr)
    clf = LogisticRegression(class_weight="balanced").fit(cnt_tr[ok][:, None], np.r_[np.ones(len(tr)), np.zeros(len(tneg))][ok])
    craw_tr = meta["logcount"].values[idx]; ok2 = np.isfinite(craw_tr)
    clf2 = LogisticRegression(class_weight="balanced").fit(craw_tr[ok2][:, None], np.r_[np.ones(len(tr)), np.zeros(len(tneg))][ok2])
    for lab, ii in ((1, te), (0, ref)):
        if len(ii) == 0:
            continue
        heldout_store.append(pd.DataFrame({
            "fold": jid, "label": lab, "axis": s[ii], "lcz": meta["lcz"].values[ii],
            "lcount": meta["logcount"].values[ii],
            "cnt_dec": clf.decision_function(np.nan_to_num(meta["lcz"].values[ii])[:, None]),
            "cnt_raw_dec": clf2.decision_function(np.nan_to_num(meta["logcount"].values[ii])[:, None])}))
    log(f"  {name}: C={ax.C} cvAUC={ax.cv_auc[ax.C]:.3f} median={med:.2f} p95ref={p95:.2f} nref={len(ref)} pass={med > p95}")
loco = pd.DataFrame(loco_rows)
n_g1a = int(loco["pass_g1a"].sum())
G1A_PASS = n_g1a >= 9

# ------------------------------------------------------------ sensitivity: literal sampling (no reserved reference)
log("sensitivity: literal sampling without reservation")
lit_rows = []
for name, jid, cls in POS:
    tr = np.concatenate([pos_idx[i] for _, i, _ in POS if i != jid]); te = pos_idx[jid]
    ax, idx, tneg = sc.fit_fold(X, meta, order, tr)
    ref = sc.reference_dmso(meta, te, tneg)
    s_ = sc.score_rows(ax, X, meta)
    sr = s_[ref]; ok_ = np.isfinite(sr).sum() > 0
    med = float(np.nanmedian(s_[te]))
    p95 = float(np.nanpercentile(sr, 95)) if ok_ else np.nan
    lit_rows.append(dict(compound=name, n_ref_dmso=int(np.isfinite(sr).sum()), median_well_score=med, p95_ref=p95,
                         pass_g1a_literal=bool(ok_ and med > p95)))
lit = pd.DataFrame(lit_rows)
lit_cls = []
for cls in sc.CLASSES:
    te = np.concatenate([pos_idx[i] for _, i, c in POS if c == cls])
    tr = np.concatenate([pos_idx[i] for _, i, c in POS if c != cls])
    ax, idx, tneg = sc.fit_fold(X, meta, order, tr)
    ref = sc.reference_dmso(meta, te, tneg)
    s_ = sc.score_rows(ax, X, meta)
    lit_cls.append(dict(held_out_class=cls, n_ref_dmso=len(ref),
                        auc=sc.auc_from_scores(s_[te], s_[ref]) if len(ref) else np.nan))
lit_cls = pd.DataFrame(lit_cls)
log("literal G1a passes:", int(lit.pass_g1a_literal.sum()), "| class AUCs:", lit_cls.auc.round(3).tolist())

# ------------------------------------------------------------ G2 evaluation
g2 = pd.DataFrame(g2_rows)
ind_s = g2[g2.kind == "inducer"]["score"].values
non_s = g2[g2.kind == "matched_noninducer"]["score"].values
g2_auc = sc.auc_from_scores(ind_s, non_s)
pair = []
for name, jid, _ in POS:
    si = g2[(g2.kind == "inducer") & (g2.jcp == jid)]["score"].iloc[0]
    sn = g2[(g2.kind == "matched_noninducer") & (g2.inducer == name)]["score"].values
    pair += list((si > sn) + 0.5 * (si == sn))
g2_pair_auc = float(np.mean(pair))
brng = np.random.default_rng(sc.SEED)
boot = []
for _ in range(2000):
    a = brng.choice(ind_s, len(ind_s)); b = brng.choice(non_s, len(non_s))
    boot.append(sc.auc_from_scores(a, b))
g2_ci = (float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5)))
G2_PASS = g2_auc >= 0.65
act_diff = [abs(r.activity - ind_act[POS[[p[0] for p in POS].index(r.inducer)][1]]) for r in g2[g2.kind == "matched_noninducer"].itertuples()]
log(f"G2 AUC pooled={g2_auc:.3f} pairwise={g2_pair_auc:.3f} CI={g2_ci}")

# ------------------------------------------------------------ G1b: leave-one-class-out
log("G1b LOCO classes")
cls_rows = []
for cls in sc.CLASSES:
    te = np.concatenate([pos_idx[i] for _, i, c in POS if c == cls])
    tr = np.concatenate([pos_idx[i] for _, i, c in POS if c != cls])
    ax, idx, tneg = sc.fit_fold(X, meta, order, tr, test_idx=te)
    assert not np.isin(te, idx).any()
    ref = sc.reference_dmso(meta, te, tneg)
    assert not np.isin(ref, idx).any()
    s = sc.score_rows(ax, X, meta)
    auc = sc.auc_from_scores(s[te], s[ref])
    cls_rows.append(dict(held_out_class=cls, n_test_wells=len(te), n_ref_dmso=int(np.isfinite(s[ref]).sum()),
                         n_train_pos=len(tr), n_train_neg=len(tneg), C=ax.C, inner_cv_auc=ax.cv_auc[ax.C],
                         auc=auc, pass_g1b=bool(auc >= 0.75)))
    log(f"  {cls}: AUC={auc:.3f} nref={len(ref)}")
clsdf = pd.DataFrame(cls_rows)
G1B_PASS = bool(clsdf["pass_g1b"].all())
G1_PASS = G1A_PASS and G1B_PASS

# ------------------------------------------------------------ final axis (all 13) and G3
log("final axis on all 13 inducers")
axF, idxF, tnegF = sc.fit_fold(X, meta, order, all_pos)
sF = sc.score_rows(axF, X, meta)
poscon_rows = []
for pname, pid in sc.POSCON8.items():
    r = dict(poscon=pname, jcp=pid)
    for ptype in ("COMPOUND", "ORF", "CRISPR"):
        ii = by_jcp[pid][meta["ptype"].values[by_jcp[pid]] == ptype]
        v = sF[ii]
        r[f"score_{ptype}"] = float(np.nanmedian(v)) if np.isfinite(v).any() else np.nan
        r[f"n_wells_{ptype}"] = int(np.isfinite(v).sum())
    poscon_rows.append(r)
g3 = pd.DataFrame(poscon_rows)


def sp(col):
    d = g3.dropna(subset=["score_COMPOUND", col])
    if len(d) < 3:
        return np.nan, len(d)
    return float(spearmanr(d["score_COMPOUND"], d[col]).statistic), len(d)


rho_orf, n_orf = sp("score_ORF")
rho_crispr, n_crispr = sp("score_CRISPR")
G3_PASS = bool(np.isfinite(rho_orf) and np.isfinite(rho_crispr) and rho_orf >= 0.7 and rho_crispr >= 0.7)
log(f"G3 rho ORF={rho_orf} (n={n_orf}) CRISPR={rho_crispr} (n={n_crispr})")

# comparison class (never trained), scored with the final axis
comp_rows = []
for name, jid, cls in sc.COMPARATORS:
    for lab, ii in (("all_wells", by_jcp.get(jid, np.array([], int))),
                    ("COMPOUND_plates", by_jcp.get(jid, np.array([], int))[meta["ptype"].values[by_jcp.get(jid, np.array([], int))] == "COMPOUND"])):
        if len(ii) == 0:
            continue
        ref = sc.reference_dmso(meta, ii, tnegF)
        p95 = float(np.nanpercentile(sF[ref], 95))
        comp_rows.append(dict(compound=name, jcp=jid, subset=lab, n_wells=len(ii), n_ref_dmso=len(ref),
                              median_score=float(np.nanmedian(sF[ii])), p95_ref=p95,
                              frac_above_p95=float(np.nanmean(sF[ii] > p95))))
compdf = pd.DataFrame(comp_rows)
# in-sample final-axis scores of the 13 for the LOCO table
loco["final_axis_median_score_in_sample"] = [float(np.nanmedian(sF[pos_idx[i]])) for _, i, _ in POS]

# ------------------------------------------------------------ G4 (report only)
hs = pd.concat(heldout_store, ignore_index=True)
ok = hs["axis"].notna() & hs["lcz"].notna()
h = hs[ok]
g4 = dict(
    n_wells=int(len(h)), n_pos=int((h.label == 1).sum()),
    axis_loco_pooled_auc=sc.auc_from_scores(h[h.label == 1]["axis"], h[h.label == 0]["axis"]),
    count_only_auc_recentred=sc.auc_from_scores(h[h.label == 1]["cnt_dec"], h[h.label == 0]["cnt_dec"]),
    count_only_auc_raw_logcount=sc.auc_from_scores(h[h.label == 1]["cnt_raw_dec"], h[h.label == 0]["cnt_raw_dec"]),
    pearson_axis_vs_lcz=float(np.corrcoef(h["axis"], h["lcz"])[0, 1]),
    spearman_axis_vs_lcz=float(spearmanr(h["axis"], h["lcz"]).statistic),
    partial_corr_axis_lcz_given_label=sc.partial_corr(h["axis"].values, h["lcz"].values, h["label"].values),
    mean_lcz_inducers=float(h[h.label == 1]["lcz"].mean()), mean_lcz_dmso=float(h[h.label == 0]["lcz"].mean()),
)
# axis AUC per pooled fold also for reference when counts are partialled out
log("G4", g4)

# ------------------------------------------------------------ DECISION
if G1_PASS and G3_PASS and G2_PASS:
    DECISION = "GO"
elif G1_PASS and G3_PASS:
    DECISION = "CONDITIONAL"
else:
    DECISION = "NO-GO"
log("DECISION", DECISION)

# ------------------------------------------------------------ write outputs
loco.to_csv(OUT + "/loco_per_compound.tsv", sep="\t", index=False)
clsdf.to_csv(OUT + "/class_out_auc.tsv", sep="\t", index=False)
g2.to_csv(OUT + "/g2_matched_set.tsv", sep="\t", index=False)
g3.to_csv(OUT + "/g3_poscon_table.tsv", sep="\t", index=False)
lit.to_csv(OUT + "/sensitivity_literal_g1a.tsv", sep="\t", index=False)
lit_cls.to_csv(OUT + "/sensitivity_literal_g1b.tsv", sep="\t", index=False)
compdf.to_csv(OUT + "/comparison_class_scores.tsv", sep="\t", index=False)
pos_df.to_csv(OUT + "/positives_sanity.tsv", sep="\t", index=False)
pd.DataFrame({"feature": FEATS, "mean": axF.mean, "sd": axF.sd, "coef_standardised": axF.coef_std,
              "coef_raw_units": axF.coef_raw.astype(float)}).to_csv(OUT + "/final_axis_coefficients.tsv", sep="\t", index=False)
json.dump(dict(C=axF.C, inner_cv_auc_by_C={str(k): v for k, v in axF.cv_auc.items()},
               intercept_standardised=axF.intercept_std, intercept_raw_units=axF.intercept_raw,
               n_train_pos=int(len(all_pos)), n_train_neg=int(len(tnegF)), seed=sc.SEED,
               positives=[i for _, i, _ in POS],
               score_definition="decision_function = sum(coef_raw_units*x)+intercept_raw_units, then per plate (raw - median(neg ctrl))/(1.4826*MAD(neg ctrl))"),
          open(OUT + "/final_axis_meta.json", "w"), indent=1)
RUNTIME = time.time() - T0
prov = f"""file: all_v1.0b_featselect.parquet (ALL/v1.0b profiles_wellpos_cc_var_mad_outlier_featselect.parquet)
path: {PQ}
bytes: {FSIZE}
sha256: {SHA}
rows in file: {len(m)}  features: {len(FEATS)}  (feature list equals ALL_v1.0b_featselect_614_features.txt: {set(feat_txt) == set(FEATS)})
rows loaded: {len(ms)} (compound/TARGET2 plate wells {int(np.asarray(comp).sum())}; ORF-plate control+poscon wells {int(np.asarray(orf).sum())}; CRISPR-plate control+poscon wells {int(np.asarray(crispr).sum())})
NaN feature values replaced by 0: {n_nan}
cell count merge match fraction: {cc_match:.6f}
seed: {sc.SEED}
python: {platform.python_version()}  numpy {np.__version__}  pandas {pd.__version__}  pyarrow {pyarrow.__version__}  scikit-learn {sklearn.__version__}  scipy {scipy.__version__}
date: {datetime.datetime.now().isoformat(timespec='seconds')}
run time seconds: {RUNTIME:.0f}
"""
open(OUT + "/provenance.txt", "w").write(prov)

# report
P = lambda b: "PASS" if b else "FAIL"
L = []
L.append("# SLAM feasibility gate report\n")
L.append(f"Decision: **{DECISION}**\n")
L.append("Computed by `code/gate.py` per `03_Preregistration.md`. Compound and control wells only; no ORF or CRISPR gene reagent was loaded or scored (see Blinding).\n")
L.append("## Gate results\n")
L.append("| Test | Number | Threshold | Result |\n|---|---|---|---|")
L.append(f"| G1a leave-one-compound-out | {n_g1a} of {len(POS)} inducers above plate-matched DMSO 95th percentile | at least 9 of 13 | {P(G1A_PASS)} |")
for r in clsdf.itertuples():
    L.append(f"| G1b held-out class {r.held_out_class} | AUC {md(r.auc)} | at least 0.75 | {P(r.pass_g1b)} |")
L.append(f"| G2 inducers vs activity-matched non-inducers | AUC {md(g2_auc)} (bootstrap 95% interval {md(g2_ci[0])} to {md(g2_ci[1])}) | at least 0.65 | {P(G2_PASS)} |")
L.append(f"| G3 compound vs ORF plates (poscons) | Spearman rho {md(rho_orf)} (n = {n_orf} compounds) | at least 0.7 | {P(np.isfinite(rho_orf) and rho_orf >= 0.7)} |")
L.append(f"| G3 compound vs CRISPR plates (poscons) | Spearman rho {md(rho_crispr)} (n = {n_crispr} compounds) | at least 0.7 | {P(np.isfinite(rho_crispr) and rho_crispr >= 0.7)} |")
L.append(f"| G4 (report only) count-only AUC | {md(g4['count_only_auc_recentred'])} (plate-recentred log count); {md(g4['count_only_auc_raw_logcount'])} (raw log count) | none | report |")
L.append(f"| G4 (report only) partial correlation axis vs log count | {md(g4['partial_corr_axis_lcz_given_label'])} (given inducer/DMSO label) | none | report |\n")
L.append(f"G1 = {P(G1_PASS)} (G1a {P(G1A_PASS)}, G1b {P(G1B_PASS)}); G2 = {P(G2_PASS)}; G3 = {P(G3_PASS)}.\n")
L.append(f"## Decision label: {DECISION}\n")
L.append("Rule: G1a, G1b, G2, G3 all pass gives GO; G1 and G3 pass with G2 failing gives CONDITIONAL; G1 or G3 failing gives NO-GO.\n")
L.append("## Important caveat for G3\n")
L.append(f"Only 4 of the 8 compound positive controls (AMG900, LY2109761, quinidine, TC-S-7004) have wells on ORF plates ({', '.join(f'{r.poscon}: {r.n_wells_ORF}' for r in g3.itertuples())} wells). The ORF Spearman is therefore on n = {n_orf} compounds, where rho can take only a few coarse values. All 8 are on CRISPR plates (n = {n_crispr}). Per the preregistered rule the number is compared with 0.7 as it stands; the lead should weigh the n = {n_orf} limitation.\n")
L.append("## G1a per-compound leave-one-compound-out\n")
L.append(loco[["cls", "compound", "n_wells", "n_plates", "n_train_neg", "n_ref_dmso", "C", "inner_cv_auc", "median_well_score", "p95_ref", "frac_wells_above_p95", "well_vs_ref_auc", "pass_g1a"]].to_markdown(index=False, floatfmt=".3f") + "\n")
L.append("## G1b leave-one-class-out\n")
L.append(clsdf.to_markdown(index=False, floatfmt=".3f") + "\n")
L.append("## Sensitivity: literal DMSO sampling (no reserved reference)\n")
L.append("Main results reserve half of the DMSO wells on each held-out compound's or class's plates so that a held-out reference always exists (many inducers share plates, and the literal 10-per-positive-well draw can use up every DMSO well; see Implementation choices). Literal sampling, with an empty reference counted as a fail:\n")
L.append(f"G1a literal: {int(lit.pass_g1a_literal.sum())} of {len(lit)} pass.\n")
L.append(lit.to_markdown(index=False, floatfmt=".3f") + "\n")
L.append(lit_cls.to_markdown(index=False, floatfmt=".3f") + "\n")
L.append("## G2 matched set summary\n")
L.append(f"Pool of eligible non-inducers: {len(pool)} compounds (at least 3 wells, Drug Repurposing Hub mechanism annotation, not among the 13 positives or 3 mitotic comparators). Matched: {len(matched_all)} (10 per inducer, no replacement). Median absolute activity difference between an inducer and its matches: {np.median(act_diff):.3f}; maximum {np.max(act_diff):.3f}. Pairwise AUC (each inducer only against its own 10 matches, same model): {md(g2_pair_auc)}. Pool members that also appear in the senescence_inducer_hits file: {n_pool_in_hits}. Full list with activity and scores: `g2_matched_set.tsv`.\n")
gg = g2.copy(); gg["score"] = gg["score"].round(3); gg["activity"] = gg["activity"].round(2)
L.append(gg[gg.kind == "inducer"][["inducer", "activity", "score"]].to_markdown(index=False) + "\n")
L.append("## G3 positive-control table (final axis trained on all 13)\n")
L.append(g3.to_markdown(index=False, floatfmt=".3f") + "\n")
L.append("## G4 (report only)\n")
L.append("\n".join(f"- {k}: {md(v,4) if isinstance(v, float) else v}" for k, v in g4.items()) + "\n")
L.append("Definitions: held-out wells are the LOCO held-out inducer wells and their plate-matched DMSO reference wells pooled over the 13 folds; log count is re-centred per plate on DMSO (lcz). Count-only classifier is a 1-feature logistic regression trained in the same fold on the same training wells. Partial correlation regresses both axis score and lcz on the inducer/DMSO label.\n")
L.append("## Comparison class (mitotic, never trained), scored with the final axis\n")
L.append(compdf.to_markdown(index=False, floatfmt=".3f") + "\n")
L.append("## Sanity facts\n")
L.append(f"- Positive wells used: {n_pos_total} on {n_plates_total} plates in total; per inducer below. Inducers dropped: {dropped if dropped else 'none'}.")
L.append(f"- Plate-matched DMSO negatives in the final (all-13) fit: {len(tnegF)} wells (up to 10 per positive well, distinct wells within a plate, so plates with several positive wells are capped by the plate's DMSO wells).")
L.append(f"- DMSO wells loaded: {int(meta['dmso'].sum())}.\n")
L.append(pos_df.to_markdown(index=False) + "\n")
L.append("## Blinding\n")
L.append("Rows loaded from ORF and CRISPR plates were restricted by perturbation id to the negative controls (ORF: JCP2022_915128 to 915131; CRISPR: JCP2022_800001, 800002) and the 8 compound positive controls; this was asserted in code before any feature was read. No gene reagent score was computed.\n")
L.append(n_gene_loaded.rename("wells").reset_index().to_markdown(index=False) + "\n")
L.append("## Implementation choices\n")
L.append("""- Plate key is source plus plate id. Re-centring uses all negative-control wells of the plate (including those that were training negatives), as in the preregistration; only the G1 reference excludes training negatives.
- Reference reservation (deviation from the literal reading, flagged): in every LOCO and class-out fold, half (rounded up) of the DMSO wells of each held-out plate, taken from the seeded permutation, are never drawn as training negatives; the G1 reference is then all DMSO wells on the held-out plates that were not training negatives (so always at least that reserved half). Without it etoposide had zero reference wells because its plate-mates exhaust the plate's DMSO. The literal version is reported as a sensitivity. The final all-13 axis uses no reservation.
- DMSO negatives: for each plate with k training positive wells, the first min(10k, number of DMSO wells) of one seeded (20261201) random permutation of that plate's DMSO wells; so negatives are distinct within a plate.
- G1 reference for a held-out compound or class: DMSO wells on its plates that were not training negatives in that fold, pooled over its plates; 95th percentile by numpy linear interpolation; pass is strict greater-than.
- Inner CV: GroupKFold(5) by plate on training rows, AUC, ties go to the smaller C, refit on all training rows; repeated inside every fold.
- G1b AUC pools all held-out class wells against pooled reference DMSO wells of the class plates.
- G2 activity: Euclidean distance in the 614-feature file space of each COMPOUND or TARGET2 well from the mean of DMSO wells on its plate; compound activity is the median over its wells. Matching is greedy in a seeded random inducer order, nearest 10 by absolute activity difference, without replacement across inducers. Mechanism annotation = non-empty moa through exact InChIKey match to the Drug Repurposing Hub file. Each inducer's score is its LOCO perturbation score; each matched non-inducer is scored with the same fold model as its inducer. Reported AUC pools 13 inducers against 130 matched compounds; the within-match pairwise AUC is secondary.
- G3: poscon score per plate type is the median over that plate type's per-plate re-centred wells; Spearman over compounds present on both plate types (ORF n=4, CRISPR n=8). Compound plates means plate type COMPOUND.
- G4: definitions as stated above (the preregistration says only report).
""")
open(OUT + "/gate_report.md", "w").write("\n".join(L))
log("DONE; outputs in", OUT, "runtime", RUNTIME)
