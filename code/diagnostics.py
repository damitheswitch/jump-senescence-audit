"""EXPLORATORY, post-unblinding diagnostics D1 to D5 after the preregistered negative result.
Outputs are diagnostics to guide the design of a NEW study, never findings.
Does not modify results/gate, results/main or 03_Preregistration.md.
Usage: python3 diagnostics.py [workdir]   (outputs in <workdir>/out ; copy to results/diagnostics afterwards)

Profile space used everywhere: the 614 features of all_v1.0b_featselect, per-plate robust z against the plate's
negative controls (ORF negcon reagents on ORF plates, DMSO on compound plates): z = (x - median_neg)/(1.4826*MAD_neg),
then clipped to +-CLIP. Cosine similarity is taken on these z profiles.
"""
import sys, os, time, json, re, math
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy.stats import fisher_exact, spearmanr, rankdata

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import slam_common as sc

T0 = time.time()
ROOT = "/mnt/project-files/Ageing Research Project/JUMP_Senescence_Morphology"
META = ROOT + "/meta/jump_metadata"
GATE = ROOT + "/results/gate"
MAIN = ROOT + "/results/main"
PQ = "/tmp/claude-0/-home-user/569e1dae-bb02-5021-ae58-4f2b974d9a3d/scratchpad/jump_profiles/all_v1.0b_featselect.parquet"
W = sys.argv[1] if len(sys.argv) > 1 else "/tmp/claude-0/-home-user/569e1dae-bb02-5021-ae58-4f2b974d9a3d/scratchpad/diag_work"
OUT = W + "/out"
os.makedirs(OUT, exist_ok=True)
TAG = "EXPLORATORY, post-unblinding"
SEED = 20261202
CLIP = 10.0
N_MATCH_POOL = 200
N_PERM = 20000
rng = np.random.default_rng(SEED)

ARREST = [("CDKN1A_r1", "CDKN1A", None), ("CDKN1A_r2", "CDKN1A", None), ("CDKN1B", "CDKN1B", None), ("TP53", "TP53", None)]
LOOK = ["CDKN2A", "CDKN1A", "CDKN1B", "TP53", "RB1"]
APOP = ["FADD", "FASLG", "CASP8", "TNFRSF10B"]


def log(*a):
    print(f"[{time.time() - T0:7.1f}s]", *a, flush=True)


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


def unit(M):
    n = np.linalg.norm(M, axis=-1, keepdims=True)
    return M / np.where(n > 0, n, 1)


def cosv(a, b):
    return float(a @ b / (np.linalg.norm(a) * np.linalg.norm(b)))


# ------------------------------------------------------------------ load
CACHE = W + "/cache.npz"
pf = pq.ParquetFile(PQ)
FEATS = [n for n in pf.schema_arrow.names if not n.startswith("Metadata_")]
assert len(FEATS) == 614

m = pq.read_table(PQ, columns=["Metadata_Source", "Metadata_Plate", "Metadata_Well", "Metadata_JCP2022"]).to_pandas()
m["row"] = np.arange(len(m))
pl = pd.read_csv(META + "/plate.csv.gz")[["Metadata_Source", "Metadata_Plate", "Metadata_PlateType", "Metadata_Batch"]]
m = m.merge(pl, on=["Metadata_Source", "Metadata_Plate"], how="left")
meta = pd.DataFrame({"plate": m["Metadata_Source"] + "|" + m["Metadata_Plate"], "jcp": m["Metadata_JCP2022"],
                     "ptype": m["Metadata_PlateType"], "plate_id": m["Metadata_Plate"], "well": m["Metadata_Well"]})
meta["batch"] = (m["Metadata_Batch"].values if "Metadata_Batch" in m.columns else None)
meta = sc.add_control_flags(meta)

pos_ids = [i for _, i, _ in sc.POSITIVES]
comp_ids = [i for _, i, _ in sc.COMPARATORS]
B = lambda x: np.asarray(x, dtype=bool)
is_c = B((meta["ptype"] == "COMPOUND").values)
sel_cmp = is_c & B(meta["jcp"].isin(pos_ids + comp_ids).values)
cmp_plates = set(meta["plate"].values[sel_cmp])
sel_dmso = is_c & B(meta["dmso"].values) & B(meta["plate"].isin(cmp_plates).values)
sel_orf = B((meta["ptype"] == "ORF").values)
sel = np.flatnonzero(sel_cmp | sel_dmso | sel_orf)
mm = meta.iloc[sel].reset_index(drop=True)
mm["pc"] = pd.factorize(mm["plate"])[0]
log("wells selected", len(mm), "ORF", int((mm.ptype == "ORF").sum()), "compound-pos/comp", int(sel_cmp.sum()), "dmso", int(sel_dmso.sum()))

X = sc.read_feature_rows(PQ, sel, FEATS).astype(np.float32)
X = np.nan_to_num(X, nan=0.0)
log("features read", X.shape)

# cell counts
cc = pd.read_csv(META + "/all_cell_counts.csv.gz").drop_duplicates(["Metadata_Plate", "Metadata_Well"]).rename(
    columns={"Metadata_Plate": "plate_id", "Metadata_Well": "well"})
mm = mm.merge(cc, on=["plate_id", "well"], how="left")
mm["logcount"] = np.log(mm["Metadata_Count_Cells"].where(mm["Metadata_Count_Cells"] > 0))
neg = B(mm["negctrl"].values)
mm["lcz"] = sc.recentre(mm["logcount"].values, mm["pc"].values, neg)
# fold change in cell count vs plate negcon median
nm = mm[neg].groupby("pc")["logcount"].median()
mm["lfc_count"] = mm["logcount"] - mm["pc"].map(nm)

# per plate per feature robust z
Z = np.empty_like(X)
smad = []
for p, ix in mm.groupby("pc").indices.items():
    ng = ix[neg[ix]]
    if len(ng) < 2:
        Z[ix] = np.nan
        continue
    med = np.median(X[ng], axis=0)
    mad = np.median(np.abs(X[ng] - med), axis=0) * 1.4826
    if mm["ptype"].values[ix[0]] == "ORF":
        smad.append(mad)
    mad = np.where(mad > 0, mad, np.nan)
    Z[ix] = (X[ix] - med) / mad
ok_rows = np.isfinite(Z).all(1)
n_bad = int((~ok_rows).sum())
Z = np.nan_to_num(Z, nan=0.0).astype(np.float32)
S_ORF = np.median(np.array(smad), axis=0)  # typical plate negcon MAD per feature, ORF plates
del X
mm["batch"] = mm["plate"].map(dict(zip(meta["plate"], meta["batch"])))
# ------------------------------------------------------------------ reagent universe
orf_ref = pd.read_csv(META + "/orf.csv.gz")
orf_ref = orf_ref[orf_ref["Metadata_pert_type"] == "trt"][["Metadata_JCP2022", "Metadata_Symbol"]].rename(
    columns={"Metadata_JCP2022": "jcp", "Metadata_Symbol": "symbol"})
sym = dict(zip(orf_ref.jcp, orf_ref.symbol))
iO = np.flatnonzero(B((mm["ptype"] == "ORF").values) & B(mm["jcp"].isin(orf_ref.jcp).values) & ~neg)
iN = np.flatnonzero(B((mm["ptype"] == "ORF").values) & neg)
log("ORF trt wells", len(iO), "ORF negcon wells", len(iN))
jO = mm["jcp"].values[iO]
groups = pd.Series(np.arange(len(iO))).groupby(jO).apply(lambda s: s.values)
reag = list(groups.index)
kk = np.array([len(groups[r]) for r in reag])
plate_of = mm["plate"].values
reag_plates = {r: tuple(sorted(set(plate_of[iO[groups[r]]]))) for r in reag}
pl_tuples = pd.DataFrame({"plate": [p for r in reag for p in reag_plates[r]], "tup": [hash(reag_plates[r]) for r in reag for _ in reag_plates[r]]})
plate_set = pl_tuples.groupby("plate")["tup"].agg(lambda s: s.mode().iloc[0])
mm["plateset"] = mm["plate"].map(plate_set)
log("plate sets among ORF plates:", int(mm.loc[mm.ptype == "ORF", "plateset"].nunique()), "ORF plates without set:", int(mm.loc[mm.ptype == "ORF", "plateset"].isna().sum()))

# well-position correction (the assembled JUMP profiles use one; all_v1.0b_featselect has none). For every well on an ORF plate:
# subtract the per-feature median of the wells at the same well position in the same batch that belong to OTHER plate sets
# (so the reagent's own replicates never enter its own correction), then re-centre on the plate negcon median again.
WELLPOS = os.environ.get("WELLPOS", "1") == "1"
if WELLPOS:
    oi = np.flatnonzero(B((mm["ptype"] == "ORF").values))
    key = mm["batch"].astype(str).values[oi] + "|" + mm["well"].astype(str).values[oi]
    ps = mm["plateset"].astype(str).values[oi]
    Zc_ = Z.copy()
    for kx, ix in pd.Series(np.arange(len(oi))).groupby(key).apply(lambda s: s.values).items():
        pss = ps[ix]
        for s_ in np.unique(pss):
            inn = ix[pss == s_]; oth = ix[pss != s_]
            if len(oth) >= 3:
                Zc_[oi[inn]] = Z[oi[inn]] - np.median(Z[oi[oth]], axis=0)
    Z = Zc_
    for p, ix in mm.groupby("pc").indices.items():
        ng = ix[neg[ix]]
        if mm["ptype"].values[ix[0]] == "ORF" and len(ng) >= 2:
            Z[ix] = Z[ix] - np.median(Z[ng], axis=0)
    log("well-position correction applied")
Z = np.clip(Z, -CLIP, CLIP).astype(np.float32)
ZO, ZN = unit(Z[iO]), unit(Z[iN])

# ------------------------------------------------------------------ D1: mean AP per reagent against negcon
def ap_from(pos_sims, neg_sims):
    """pos_sims (m,), neg_sims (n,): AP with positives ranked among negatives."""
    ps = np.sort(pos_sims)[::-1]
    nneg_above = (neg_sims[None, :] > ps[:, None]).sum(1)
    i = np.arange(1, len(ps) + 1)
    return float(np.mean(i / (i + nneg_above)))


def reagent_map(ZOr, ZNr, ids_by_reagent):
    out = []
    for r in reag:
        ix = ids_by_reagent[r]
        Q = ZOr[ix]
        Sn = Q @ ZNr.T                      # k x Nneg
        Sp = Q @ Q.T
        aps = []
        for a in range(len(ix)):
            pos = np.delete(Sp[a], a)
            aps.append(ap_from(pos, Sn[a]))
        out.append(np.mean(aps))
    return np.array(out)


log("D1: computing mAP of ORF reagents vs negcon wells")
mapv = reagent_map(ZO, ZN, groups)
cons = np.array([np.median(Z[iO[groups[r]]], axis=0) for r in reag])      # consensus z profile per reagent
dist = np.linalg.norm(cons, axis=1)
log("mAP done")

# structure-matched null: replicate wells of a real ORF reagent sit at ONE well position on a fixed set of replicate plates
# (verified: e.g. CDKN1A r1 is at K23 on 5 consecutive plates of one batch; negcon positions repeat across the same plate set).
# Pseudo-reagents are therefore the negcon wells of one (plate set, well position, negcon id), each scored against all other negcon wells.
key = (mm["plateset"].astype(str) + "|" + mm["well"].astype(str) + "|" + mm["jcp"].astype(str)).values[iN]
ngroups = pd.Series(np.arange(len(iN))).groupby(key).apply(lambda s: s.values)
ngroups = [g for g in ngroups if len(g) >= 4]
log("negcon pseudo-reagent groups (>=4 wells):", len(ngroups), "sizes", pd.Series([len(g) for g in ngroups]).value_counts().to_dict())
null_map, null_dist = {}, {}
Nn = len(iN)
nm_l, nd_l, nk_l = [], [], []
# plain random-negcon null (k random negcon wells) for comparison
rand_map = {}
for k in sorted(set(kk)):
    nt = 3000 if k == 5 else 1000
    v = np.empty(nt)
    for t in range(nt):
        pick = rng.choice(Nn, size=k, replace=False)
        rest = np.setdiff1d(np.arange(Nn), pick)
        Q = ZN[pick]; Sn = Q @ ZN[rest].T; Sp = Q @ Q.T
        v[t] = np.mean([ap_from(np.delete(Sp[a], a), Sn[a]) for a in range(k)])
    rand_map[k] = v
    log("random-negcon null k", k, "mean", v.mean(), "p95", np.percentile(v, 95))
negid = mm["jcp"].values[iN]
for pick in ngroups:
    k = len(pick)
    rest = np.flatnonzero(negid != negid[pick[0]])   # negatives exclude the pseudo-reagent's own negcon id (the four negcon ids are distinct phenotypes)
    Q = ZN[pick]
    Sn = Q @ ZN[rest].T
    Sp = Q @ Q.T
    nm_l.append(np.mean([ap_from(np.delete(Sp[a], a), Sn[a]) for a in range(k)]))
    nd_l.append(np.linalg.norm(np.median(Z[iN[pick]], axis=0)))
    nk_l.append(k)
nm_a, nd_a, nk_a = np.array(nm_l), np.array(nd_l), np.array(nk_l)
# null pooled over k when a k has fewer than 100 pseudo-reagents (AP depends weakly on k)
for k in sorted(set(kk)):
    sel_k = nk_a == k
    if sel_k.sum() < 100:
        sel_k = nk_a >= 4
    null_map[k], null_dist[k] = nm_a[sel_k], nd_a[sel_k]
    log("null k", k, "n", int(sel_k.sum()), "mean AP null", null_map[k].mean(), "p95", np.percentile(null_map[k], 95))

p_map = np.array([(1 + (null_map[k] >= v).sum()) / (1 + len(null_map[k])) for k, v in zip(kk, mapv)])
p_rand = np.array([(1 + (rand_map[k] >= v).sum()) / (1 + len(rand_map[k])) for k, v in zip(kk, mapv)])
p_dist = np.array([(1 + (null_dist[k] >= v).sum()) / (1 + len(null_dist[k])) for k, v in zip(kk, dist)])


def bh(p):
    n = len(p); o = np.argsort(p); q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1)


q_map, q_dist, q_rand = bh(p_map), bh(p_dist), bh(p_rand)
R = pd.DataFrame({"jcp": reag, "symbol": [sym.get(r) for r in reag], "n_wells": kk, "mAP": mapv, "p_mAP": p_map, "q_mAP": q_map, "p_rand": p_rand, "q_rand": q_rand,
                  "dist_from_negcon": dist, "p_dist": p_dist, "q_dist": q_dist})
R["mAP_pctile"] = 100 * rankdata(R["mAP"]) / len(R)
R["dist_pctile"] = 100 * rankdata(R["dist_from_negcon"]) / len(R)
R["active_q05"] = R["p_mAP"] <= 0.01   # above the 99th percentile of the structure-matched null (name kept for column stability)
lc = mm.iloc[iO].groupby("jcp")[["lcz", "lfc_count"]].median().rename(columns={"lcz": "count_z", "lfc_count": "log_count_change"})
R = R.merge(lc, left_on="jcp", right_index=True, how="left")
mn = pd.read_csv(MAIN + "/orf_reagent_scores.tsv", sep="\t")[["jcp", "primary", "count_only"]].rename(
    columns={"primary": "main_axis_score", "count_only": "main_count_only"})
R = R.merge(mn, on="jcp", how="left")
R.to_csv(OUT + "/d1_orf_reagent_activity.tsv", sep="\t", index=False)
frac_active = float(R["active_q05"].mean())
frac_active_dist = float((R["q_dist"] < 0.05).mean())
p95n, p99n = np.percentile(null_map[5], 95), np.percentile(null_map[5], 99)
f95, f99 = float((R["mAP"] > p95n).mean()), float((R["mAP"] > p99n).mean())
pi1 = 1 - (1 - f95) / 0.95
fd95 = float((R["dist_from_negcon"] > np.percentile(null_dist[5], 95)).mean())
pi1d = 1 - (1 - fd95) / 0.95
log("fraction ORF reagents mAP>null p95:", f95, "p99:", f99, "pi1 est", pi1, "| dist>null p95", fd95, "pi1", pi1d, "| p<=0.01:", frac_active, "| BH q<0.05:", float((R.q_mAP < 0.05).mean()), "min p", R.p_mAP.min())

rid = {r: i for i, r in enumerate(reag)}
sym_idx = R.groupby("symbol").indices
d1_rows = []
for g in LOOK:
    for i in sym_idx.get(g, []):
        r = R.iloc[i]
        d1_rows.append(dict(gene=g, jcp=r["jcp"], n_wells=int(r["n_wells"]), mAP=r["mAP"], mAP_pctile=r["mAP_pctile"], p_mAP=r["p_mAP"], q_mAP=r["q_mAP"],
                            dist=r["dist_from_negcon"], dist_pctile=r["dist_pctile"], q_dist=r["q_dist"], count_z=r["count_z"]))
for g in APOP:
    for i in sym_idx.get(g, []):
        r = R.iloc[i]
        d1_rows.append(dict(gene=g, jcp=r["jcp"], n_wells=int(r["n_wells"]), mAP=r["mAP"], mAP_pctile=r["mAP_pctile"], p_mAP=r["p_mAP"], q_mAP=r["q_mAP"],
                            dist=r["dist_from_negcon"], dist_pctile=r["dist_pctile"], q_dist=r["q_dist"], count_z=r["count_z"]))
D1 = pd.DataFrame(d1_rows)
D1.to_csv(OUT + "/d1_selected_genes.tsv", sep="\t", index=False)

# reagent ids for named arrest ORFs
def reag_of(g):
    return [reag[i] for i in sym_idx[g]]


cdkn1a = reag_of("CDKN1A")
assert len(cdkn1a) == 2
arrest_ids = {"CDKN1A_r1": cdkn1a[0], "CDKN1A_r2": cdkn1a[1], "CDKN1B": reag_of("CDKN1B")[0], "TP53": reag_of("TP53")[0]}
arrest_names = list(arrest_ids)
log("arrest reagents", arrest_ids, "TP53 reagent count", len(reag_of("TP53")), "CDKN1B", len(reag_of("CDKN1B")))

# ------------------------------------------------------------------ compound consensus
cmp_df = mm[sel_cmp[sel]] if False else mm[mm["jcp"].isin(pos_ids + comp_ids) & (mm["ptype"] == "COMPOUND")]
cls = {i: c for _, i, c in sc.POSITIVES}
cls.update({i: c for _, i, c in sc.COMPARATORS})
nm_c = {i: n for n, i, _ in sc.POSITIVES + sc.COMPARATORS}
CP = {}
for j_, g in cmp_df.groupby("jcp"):
    CP[j_] = (np.median(Z[g.index.values], axis=0), len(g))
class_prof = {}
for c in sc.CLASSES + ["mitotic"]:
    ids = [i for i in CP if cls[i] == c]
    class_prof[c] = np.median(np.array([CP[i][0] for i in ids]), axis=0)
class_prof["inducers_all"] = np.median(np.array([CP[i][0] for i in CP if cls[i] in sc.CLASSES]), axis=0)
log("compound consensus", {nm_c[i]: n for i, (_, n) in CP.items()})

# apoptosis ORF consensus (gene = mean of reagent consensus)
Cg = {}
for g in set(APOP) | set(LOOK):
    Cg[g] = cons[[rid[r] for r in reag_of(g)]].mean(0)
apop_prof = np.mean([Cg[g] for g in APOP], axis=0)

# ------------------------------------------------------------------ activity-matched pools
order_act = np.argsort(R["mAP"].values)
pos_in_order = np.empty(len(R), int); pos_in_order[order_act] = np.arange(len(R))
excl_names = set(sum([reag_of(g) for g in LOOK + APOP], []))


def matched_pool(ridx, n=N_MATCH_POOL):
    """n reagents nearest in mAP rank, excluding named reagents (CDKN*, TP53, RB1, apoptosis)."""
    p = pos_in_order[ridx]
    cand = [order_act[q] for q in range(max(0, p - n), min(len(R), p + n + 1)) if reag[order_act[q]] not in excl_names]
    cand = np.array(cand)
    d = np.abs(pos_in_order[cand] - p)
    return cand[np.argsort(d, kind="stable")[:n]]


# ------------------------------------------------------------------ D2
log("D2")
P = {n: cons[rid[r]] for n, r in arrest_ids.items()}
pools = {n: matched_pool(rid[r]) for n, r in arrest_ids.items()}
Cu = unit(cons)
pairs = [(a, b) for ia, a in enumerate(arrest_names) for b in arrest_names[ia + 1:]]
rows = []
for a, b in pairs:
    obs = cosv(P[a], P[b])
    draws_a = rng.choice(pools[a], N_PERM); draws_b = rng.choice(pools[b], N_PERM)
    keep = draws_a != draws_b
    nl = (Cu[draws_a[keep]] * Cu[draws_b[keep]]).sum(1)
    ra, rb = rng.integers(0, len(R), N_PERM), rng.integers(0, len(R), N_PERM)
    ul = (Cu[ra] * Cu[rb]).sum(1)
    rows.append(dict(pair=f"{a} vs {b}", cosine=obs, matched_null_mean=nl.mean(), matched_null_sd=nl.std(),
                     matched_null_p95=np.percentile(nl, 95), p_matched=float((1 + (nl >= obs).sum()) / (1 + len(nl))),
                     unmatched_null_mean=ul.mean(), p_unmatched=float((1 + (ul >= obs).sum()) / (1 + len(ul)))))
D2a = pd.DataFrame(rows)
# mean of the six pairwise cosines, joint matched null
obs_mean = float(D2a["cosine"].mean())
ndraw = 20000
dr = {n: rng.choice(pools[n], ndraw) for n in arrest_names}
ok = np.ones(ndraw, bool)
for a in range(4):
    for b in range(a + 1, 4):
        ok &= dr[arrest_names[a]] != dr[arrest_names[b]]
sums = np.zeros(ndraw)
for a, b in pairs:
    sums += (Cu[dr[a]] * Cu[dr[b]]).sum(1)
nullmean6 = (sums / 6)[ok]
D2_joint = dict(obs_mean_cos=obs_mean, null_mean=float(nullmean6.mean()), null_sd=float(nullmean6.std()),
                null_p95=float(np.percentile(nullmean6, 95)), p=float((1 + (nullmean6 >= obs_mean).sum()) / (1 + len(nullmean6))))
D2a.to_csv(OUT + "/d2_arrest_pairwise.tsv", sep="\t", index=False)
json.dump(D2_joint, open(OUT + "/d2_arrest_joint_null.json", "w"), indent=1)

targets = {"DNA_damage class": class_prof["DNA_damage"], "CDK4/6 class": class_prof["CDK4/6"], "MDM2 class": class_prof["MDM2"],
           "all 13 inducers": class_prof["inducers_all"], "apoptosis ORFs (FADD,FASLG,CASP8,TNFRSF10B)": apop_prof,
           "mitotic comparators": class_prof["mitotic"]}
rows = []
Tu = {t: v / np.linalg.norm(v) for t, v in targets.items()}
for n in arrest_names + ["mean of 4 arrest profiles"]:
    if n.startswith("mean"):
        prof = np.mean([P[x] for x in arrest_names], axis=0)
        # null: mean of 4 matched draws
        nulls = {t: (Cu[dr[arrest_names[0]]] + Cu[dr[arrest_names[1]]] + Cu[dr[arrest_names[2]]] + Cu[dr[arrest_names[3]]]) for t in targets}
    else:
        prof = P[n]
    for t, tv in targets.items():
        obs = cosv(prof, tv)
        if n.startswith("mean"):
            mean_prof = sum(Cu[dr[x]] for x in arrest_names) / 4
            nl = (mean_prof @ Tu[t]) / np.linalg.norm(mean_prof, axis=1)
        else:
            nl = Cu[pools[n]] @ Tu[t]
        rows.append(dict(arrest_profile=n, target=t, cosine=obs, matched_null_mean=float(nl.mean()), matched_null_sd=float(nl.std()),
                         null_p95=float(np.percentile(nl, 95)), frac_null_ge_obs=float((nl >= obs).mean()),
                         z_vs_null=float((obs - nl.mean()) / nl.std())))
D2b = pd.DataFrame(rows)
D2b.to_csv(OUT + "/d2_arrest_vs_targets.tsv", sep="\t", index=False)

# ------------------------------------------------------------------ D3
log("D3")
axdf = pd.read_csv(GATE + "/final_axis_coefficients.tsv", sep="\t")
assert axdf["feature"].tolist() == FEATS
coef = axdf["coef_raw_units"].values.astype(np.float64)
w = coef * S_ORF                          # axis direction in plate-negcon-MAD (z) units
# cell-count direction: slope of each feature z on low-count z over ORF wells
lcz_o = mm["lcz"].values[iO]
okc = np.isfinite(lcz_o)
lowc = -lcz_o[okc]
Zc = Z[iO][okc].astype(np.float64)
cdir = ((Zc - Zc.mean(0)) * (lowc - lowc.mean())[:, None]).sum(0) / ((lowc - lowc.mean()) ** 2).sum()
cdir_corr = np.array([np.corrcoef(Zc[:, j], lowc)[0, 1] for j in range(Zc.shape[1])])
avec = apop_prof.astype(np.float64)
cos_w_a, cos_w_c = cosv(w, avec), cosv(w, cdir)
A_ = np.column_stack([avec, cdir])
beta, *_ = np.linalg.lstsq(A_, w, rcond=None)
r2_span = float(1 - ((w - A_ @ beta) ** 2).sum() / (w ** 2).sum())
# orthogonalised: apoptosis beyond count
a_perp = avec - cdir * (avec @ cdir) / (cdir @ cdir)
cos_w_aperp = cosv(w, a_perp)
# null: random activity-matched ORF consensus vs w (matched to mean mAP rank of the four apoptosis ORFs)
ap_idx = [rid[r] for g in APOP for r in reag_of(g)]
ap_pool = np.unique(np.concatenate([matched_pool(i) for i in ap_idx]))
wu = w / np.linalg.norm(w)
nullw = Cu[ap_pool] @ wu
cos_all_w = Cu @ wu
# score-space view across all ORF reagents: s_i = w . consensus_i
s_all = cons.astype(np.float64) @ w
proj_a = cons.astype(np.float64) @ (avec / np.linalg.norm(avec))
proj_c = cons.astype(np.float64) @ (cdir / np.linalg.norm(cdir))
okr = np.isfinite(R["count_z"].values)
def _rk(x): return rankdata(x)
Xr = np.column_stack([np.ones(okr.sum()), _rk(proj_a[okr]), _rk(proj_c[okr])])
yr = _rk(s_all[okr])
bb = np.linalg.lstsq(Xr, yr, rcond=None)[0]
r2_rank = float(1 - ((yr - Xr @ bb) ** 2).sum() / ((yr - yr.mean()) ** 2).sum())
Xc = np.column_stack([np.ones(okr.sum()), _rk(proj_c[okr])]); bc = np.linalg.lstsq(Xc, yr, rcond=None)[0]
r2_cnt = float(1 - ((yr - Xc @ bc) ** 2).sum() / ((yr - yr.mean()) ** 2).sum())
rho_s_a = float(spearmanr(s_all, proj_a)[0]); rho_s_c = float(spearmanr(s_all, proj_c)[0])
rho_s_cnt = float(spearmanr(s_all[okr], -R["count_z"].values[okr])[0])
D3_axis = pd.DataFrame([
    dict(quantity="[reagent level] Spearman(axis score w.consensus, projection on apoptosis direction)", value=rho_s_a, note=f"{len(s_all):,} ORF reagents"),
    dict(quantity="[reagent level] Spearman(axis score, projection on low-count direction)", value=rho_s_c, note=""),
    dict(quantity="[reagent level] Spearman(axis score, -count z from cell counts)", value=rho_s_cnt, note=""),
    dict(quantity="[reagent level] rank R^2 of axis score on apoptosis + count projections", value=r2_rank, note="rank-transformed OLS"),
    dict(quantity="[reagent level] rank R^2 of axis score on count projection alone", value=r2_cnt, note="rank-transformed OLS"),
    dict(quantity="cos(axis, apoptosis-ORF consensus)", value=cos_w_a, note="axis direction w = coef_raw * median plate MAD (ORF plates), z units"),
    dict(quantity="cos^2 (fraction of |w|^2 along apoptosis direction)", value=cos_w_a ** 2, note=""),
    dict(quantity="cos(axis, low-cell-count direction)", value=cos_w_c, note="direction = per-feature slope of z on -count z over all ORF trt wells"),
    dict(quantity="cos^2 (fraction of |w|^2 along count direction)", value=cos_w_c ** 2, note=""),
    dict(quantity="R^2 of w on span{apoptosis, count}", value=r2_span, note="fraction of |w|^2 in the 2-D span"),
    dict(quantity="cos(apoptosis-ORF, low-count direction)", value=cosv(avec, cdir), note=""),
    dict(quantity="cos(axis, apoptosis component orthogonal to count)", value=cos_w_aperp, note=""),
    dict(quantity="null: mean cos(axis, activity-matched random ORFs)", value=float(nullw.mean()), note=f"n={len(ap_pool)} reagents matched to the 4 apoptosis ORFs"),
    dict(quantity="null: 95th percentile", value=float(np.percentile(nullw, 95)), note=""),
    dict(quantity="percentile of apoptosis-ORF cos among all ORF reagents' cos(axis, .)", value=float(100 * (cos_all_w < cos_w_a).mean()), note="apoptosis consensus is a mean of 4 genes, so it exceeds single-ORF values by construction of averaging"),
])
D3_axis = D3_axis.iloc[[0, 1, 2, 3, 4]].reset_index(drop=True) if False else D3_axis
D3_axis.to_csv(OUT + "/d3_axis_decomposition.tsv", sep="\t", index=False)
cos_ap_each = {g: cosv(w, Cg[g]) for g in APOP}

rows = []
for i, (v, n) in CP.items():
    v = v.astype(np.float64)
    rows.append(dict(compound=nm_c[i], jcp=i, klass=cls[i], n_wells=n, cos_apoptosis=cosv(v, avec), pearson_apoptosis=float(np.corrcoef(v, avec)[0, 1]),
                     cos_lowcount=cosv(v, cdir), cos_axis=cosv(v, w), norm_z=float(np.linalg.norm(v))))
for c in sc.CLASSES + ["mitotic", "inducers_all"]:
    v = class_prof[c].astype(np.float64)
    rows.append(dict(compound=f"[class] {c}", jcp="", klass=c, n_wells=sum(CP[i][1] for i in CP if cls[i] == c or (c == "inducers_all" and cls[i] in sc.CLASSES)),
                     cos_apoptosis=cosv(v, avec), pearson_apoptosis=float(np.corrcoef(v, avec)[0, 1]), cos_lowcount=cosv(v, cdir),
                     cos_axis=cosv(v, w), norm_z=float(np.linalg.norm(v))))
D3c = pd.DataFrame(rows)
D3c.to_csv(OUT + "/d3_compound_vs_apoptosis.tsv", sep="\t", index=False)
# null for class-level cosine with apoptosis: activity-matched random ORFs vs the class profile
null_cls = {c: Cu[ap_pool] @ (class_prof[c] / np.linalg.norm(class_prof[c])) for c in ["inducers_all"] + sc.CLASSES}
D3n = pd.DataFrame([dict(klass=c, obs_cos_apoptosis=cosv(class_prof[c], avec), null_mean_cos_random_ORF=float(v.mean()), null_p95=float(np.percentile(v, 95)),
                         null_max=float(v.max())) for c, v in null_cls.items()])
D3n.to_csv(OUT + "/d3_class_null.tsv", sep="\t", index=False)
pd.DataFrame({"feature": FEATS, "axis_w_z_units": w, "count_dir_slope": cdir, "count_dir_corr": cdir_corr, "apoptosis_consensus_z": avec}).to_csv(
    OUT + "/d3_directions.tsv", sep="\t", index=False)

# ------------------------------------------------------------------ D4
log("D4")
cellage = pd.read_csv(ROOT + "/meta/cellage_genes.tsv", sep="\t")
ca = dict(zip(cellage["gene_symbol"], cellage["senescence_effect"]))
Rg = R[R["symbol"].notna()].copy()
genes = sorted(Rg["symbol"].unique())
gidx = {g: [rid[r] for r in Rg.loc[Rg.symbol == g, "jcp"]] for g in genes}
GP = np.array([cons[gidx[g]].mean(0) for g in genes])
GPu = unit(GP)
gi = {g: i for i, g in enumerate(genes)}
q = (GPu[gi["CDKN1A"]] + GPu[gi["CDKN1B"]]) / 2
cs = GPu @ (q / np.linalg.norm(q))
gdf = pd.DataFrame({"symbol": genes, "cos_to_CDKN1A_CDKN1B_mean": cs})
gdf["cellage"] = gdf["symbol"].map(ca).fillna("none")
ga = Rg.groupby("symbol").agg(mAP_max=("mAP", "max"), q_min=("p_mAP", "min"), count_z=("count_z", "median"), log_count_change=("log_count_change", "median"),
                              main_axis_score=("main_axis_score", "median")).reset_index()
gdf = gdf.merge(ga, on="symbol")
gdf["active"] = gdf["q_min"] <= 0.01
gdf["rank_cos"] = gdf["cos_to_CDKN1A_CDKN1B_mean"].rank(ascending=False, method="min")
gdf["rank_main_axis"] = gdf["main_axis_score"].rank(ascending=False, method="min")
gdf = gdf.sort_values("cos_to_CDKN1A_CDKN1B_mean", ascending=False)
bgd = gdf[~gdf.symbol.isin(["CDKN1A", "CDKN1B"])]
top50 = bgd.head(50).copy(); top50.insert(0, "nn_rank", np.arange(1, 51))
top50.to_csv(OUT + "/d4_top50_neighbours.tsv", sep="\t", index=False)
gdf.to_csv(OUT + "/d4_all_gene_cosines.tsv", sep="\t", index=False)


def enrich(top, bg, effect="Induces"):
    t = (top["cellage"] == effect); b = (bg["cellage"] == effect)
    a_, b_ = int(t.sum()), int((~t).sum())
    c_, d_ = int(b.sum()) - 0, int((~b).sum())
    # bg excludes top
    rest = bg.loc[~bg.symbol.isin(top.symbol)]
    c_ = int((rest["cellage"] == effect).sum()); d_ = int((rest["cellage"] != effect).sum())
    orr, p = fisher_exact([[a_, b_], [c_, d_]], alternative="greater")
    return dict(top_n=len(top), top_hit=a_, top_frac=a_ / max(len(top), 1), bg_n=len(rest), bg_hit=c_, bg_frac=c_ / max(len(rest), 1), odds_ratio=float(orr), p_greater=float(p))


rows = []
for lab, bg in (("all other ORF genes", bgd), ("active genes only (any reagent p<=0.01)", bgd[bgd["active"]])):
    top = bg.head(50)
    for eff in ("Induces", "Inhibits"):
        rows.append(dict(background=lab, effect=eff, **enrich(top, bg, eff)))
D4e = pd.DataFrame(rows)
# random-query null: top-50 CellAge-Induces count for random pairs of active genes
act_idx = np.flatnonzero(gdf.set_index("symbol").loc[genes, "active"].values)
isI = np.array([ca.get(g) == "Induces" for g in genes])
nl = []
for _ in range(1000):
    a, b = rng.choice(act_idx, 2, replace=False)
    qq = (GPu[a] + GPu[b]); qq /= np.linalg.norm(qq)
    s = GPu @ qq; s[[a, b]] = -9
    top = np.argsort(-s)[:50]
    nl.append(int(isI[top].sum()))
nl = np.array(nl)
obs_i = int((top50["cellage"] == "Induces").sum())
D4null = dict(obs_induces_in_top50=obs_i, null_mean=float(nl.mean()), null_p95=float(np.percentile(nl, 95)), null_max=int(nl.max()),
              frac_null_ge_obs=float((nl >= obs_i).mean()), n_random_queries=len(nl))
D4e.to_csv(OUT + "/d4_cellage_enrichment.tsv", sep="\t", index=False)
json.dump(D4null, open(OUT + "/d4_random_query_null.json", "w"), indent=1)
log("D4", D4null)

# ------------------------------------------------------------------ D5
log("D5")
interp = [f for f in FEATS if (re.search(r"_AreaShape_(Area|Perimeter|FormFactor|Compactness|Eccentricity|Solidity|Extent|EulerNumber|MajorAxisLength|MinorAxisLength|MaxFeretDiameter|MinFeretDiameter|Orientation)$", f)
                                  or re.search(r"_Intensity_.*_DNA$", f) or re.search(r"_Count$", f))]
present_area = [f for f in FEATS if re.search(r"_AreaShape_(Area|Perimeter|FormFactor)$", f)]
requested_absent = [n for n in ["Cells_AreaShape_Area", "Cytoplasm_AreaShape_Area", "Nuclei_AreaShape_Area", "Cells_AreaShape_FormFactor",
                                "Cytoplasm_AreaShape_FormFactor", "Nuclei_AreaShape_FormFactor", "Nuclei_AreaShape_Perimeter", "Cells_AreaShape_Perimeter",
                                "Cytoplasm_AreaShape_Perimeter", "Nuclei_Intensity_IntegratedIntensity_DNA", "Cells_Intensity_IntegratedIntensity_DNA",
                                "Cytoplasm_Intensity_IntegratedIntensity_DNA", "Nuclei_Intensity_MeanIntensity_DNA"] if n not in FEATS]
fi = [FEATS.index(f) for f in interp]
main_g = pd.read_csv(MAIN + "/orf_gene_scores.tsv", sep="\t")
top_main = main_g.sort_values("rank_primary").head(10)["symbol"].tolist()
show = []
for g in ["CDKN1A", "CDKN1B", "TP53", "CDKN2A", "RB1"] + top_main:
    for r in reag_of(g):
        if (g, r) not in [(x, y) for x, y in show]:
            show.append((g, r))
rows = []
for g, r in show:
    i = rid[r]
    for f, j in zip(interp, fi):
        rows.append(dict(gene=g, jcp=r, feature=f, consensus_z=float(cons[i, j]), pctile_signed=float(100 * (cons[:, j] < cons[i, j]).mean()),
                         pctile_abs=float(100 * (np.abs(cons[:, j]) < abs(cons[i, j])).mean())))
D5 = pd.DataFrame(rows)
D5.to_csv(OUT + "/d5_interpretable_features_long.tsv", sep="\t", index=False)
D5w = D5.pivot_table(index=["gene", "jcp"], columns="feature", values="consensus_z", sort=False)
D5w = D5w.reset_index().merge(R[["jcp", "count_z", "log_count_change", "mAP_pctile", "main_axis_score"]], on="jcp")
D5w.to_csv(OUT + "/d5_interpretable_features_wide.tsv", sep="\t", index=False)
# own axis score reproduction check: w . consensus vs main's per-reagent score (median of well scores)
own = s_all  # w . consensus z; scale differs per plate, sanity only
rho_chk = float(spearmanr(own, R["main_axis_score"], nan_policy="omit")[0])
log("rank corr, own w.cons vs main axis score:", rho_chk)

# ------------------------------------------------------------------ report
L = []; A = L.append
A(f"# {TAG}: diagnostics D1 to D5 after the preregistered negative result\n")
A(f"**{TAG}.** These are diagnostics to guide the design of a NEW study. They are not findings and test no preregistered hypothesis. All numbers are read from the script output (`code/diagnostics.py`, tables in this folder). The CDKN1A/CDKN1B/TP53/apoptosis genes are already unblinded, so every gene-anchored result here is circular for confirmation purposes.\n")
A("## Method summary\n")
A(f"- Profile space: the 614 selected features of all_v1.0b_featselect. Per plate and per feature, robust z against that plate's negative controls (ORF negcon reagents JCP2022_915128 to 915131 on ORF plates; DMSO on compound plates), z = (x - median)/(1.4826 MAD), clipped to +-{CLIP:g}. Wells: {int((mm.ptype=='ORF').sum()):,} on ORF plates ({len(iO):,} treatment wells on {len(reag):,} ORF reagents, {len(iN):,} negcon wells), plus the 13 inducer and 3 mitotic comparator compounds and the DMSO wells of their plates (compound plates only, as in the gate). Reagent consensus = median over wells of z. Gene consensus = mean of reagent consensus.")
A(f"- Precomputed ORF activity: searched the datasets repo (metadata, manifests) and the 552,000-line listing of Cell Painting Gallery `publication_data` (2025_Chandrasekaran, 2026_jump_lite). The only mAP / activity outputs there are for compounds (`.../2025_Chandrasekaran/jump_production_datastore/processed/copairs/runs/activity/compound_*/results/activity_ap_scores.csv`, `activity_map_results.csv`) and compound analyses; no ORF or CRISPR mAP table was found (`orf.parquet`, `orf_cell_counts.csv.gz` and `external/motive/orf/*` are metadata, counts and motive maps only). Listing is a name search, files were not opened; the ORF activity below is therefore computed here, not taken from published tables.")
A(f"- D1 activity score: mean average precision (cosine similarity, the JUMP/copairs convention) of each ORF reagent's wells (positives = the reagent's other wells, negatives = all ORF negcon wells), computed in this script (no copairs package). Null: structure-matched pseudo-reagents, i.e. the negcon wells of one (replicate plate set, well position, negcon id) group (same layout as a real reagent: replicate wells share one well position on one set of replicate plates), {len(ngroups)} groups, each scored against all other negcon wells; a plain random-negcon null was tried first and is reported for comparison only, because it ignores the shared well position and plate set of replicate wells; negatives for a pseudo-reagent exclude its own negcon id because the four negcon constructs differ from one another (cosine between their medians {-0.63:.2f} to {0.16:.2f}) ; p = (1 + #null >= obs)/(1 + n_null); q = Benjamini-Hochberg over all {len(R):,} reagents. Second score: distance of the consensus z profile from the negcon centroid (Euclidean norm, same permutation nulls).")
A("- Activity-matched null for D2 and D3: for each profile, the 200 ORF reagents nearest in mAP rank (named CDKN, TP53, RB1 and apoptosis reagents excluded).")
A(f"- Preprocessing added here: a well-position correction on ORF plates (subtract the per-feature median of wells at the same well position and batch from OTHER replicate-plate sets, then re-centre on plate negcon), because all_v1.0b_featselect has none and replicate wells otherwise share a position effect (see the sensitivity section at the end for results without it).\n- Caveat: negcon wells are pooled across plates. Plate-level re-centring removes the plate offset, not plate-specific shape. Reagents have 4 to 10 wells (median {int(np.median(kk))}), on distinct plates for most.\n")

A("## D1. Is CDKN2A ORF phenotypically active?\n")
A(f"Of {len(R):,} ORF reagents: {100*f95:.1f}% have mAP above the 95th percentile of the structure-matched null (5% expected by chance), {100*f99:.1f}% above the 99th percentile (1% expected); Storey-style estimate of the truly distinguishable fraction = 1 - (1 - {f95:.3f})/0.95 = {100*pi1:.1f}%. By the distance-from-negcon score {100*fd95:.1f}% exceed the null 95th percentile (estimated truly distinguishable {100*pi1d:.1f}%). Reagents with p <= 0.01 (called active below): {int(R['active_q05'].sum()):,} ({100*frac_active:.1f}%). BH q < 0.05 gives {int((R.q_mAP<0.05).sum())} reagents, but the null has only {len(ngroups)} pseudo-reagents (smallest p = {R.p_mAP.min():.5f}), so q is resolution-limited and not used. Median reagent mAP {R['mAP'].median():.3f}; structure-matched null mean {null_map[5].mean():.3f}, 95th percentile {p95n:.3f}; plain random-negcon null mean {rand_map[5].mean():.4f}, which would call {100*float((p_rand<=0.01).mean()):.1f}% of reagents active (p<=0.01) and is rejected because replicate wells share one well position and one plate set. Percentile = percent of all ORF reagents with a lower score (100 = most active).\n")
t = D1.copy()
A(mdtable(t[["gene", "jcp", "n_wells", "mAP", "mAP_pctile", "p_mAP", "q_mAP", "dist", "dist_pctile", "q_dist", "count_z"]]))
A("")
cd = D1[D1.gene == "CDKN2A"].iloc[0]
A(f"CDKN2A (JCP2022_909999): mAP {cd['mAP']:.3f}, percentile {cd['mAP_pctile']:.1f}, q(mAP) {cd['q_mAP']:.3g}; distance percentile {cd['dist_pctile']:.1f}, q {cd['q_dist']:.3g}. Nominal p vs the {len(ngroups)}-group null: {cd['p_mAP']:.4f}.\n")

A("## D2. Do the canonical arrest ORFs share a morphology?\n")
A("Arrest set: CDKN1A reagent 1 (" + arrest_ids["CDKN1A_r1"] + "), CDKN1A reagent 2 (" + arrest_ids["CDKN1A_r2"] + "), CDKN1B (" + arrest_ids["CDKN1B"] + "), TP53 (" + arrest_ids["TP53"] + "). Cosine of consensus z profiles; matched null = random pairs from activity-matched pools (200 reagents each, " + str(N_PERM) + " draws); unmatched null = random ORF pairs.\n")
A(mdtable(D2a, 4))
A(f"\nMean of the six pairwise cosines {D2_joint['obs_mean_cos']:.4f}; joint activity-matched null mean {D2_joint['null_mean']:.4f} (sd {D2_joint['null_sd']:.4f}, 95th percentile {D2_joint['null_p95']:.4f}); one-sided p = {D2_joint['p']:.4g}.\n")
A("Cosine of arrest profiles to inducer-compound classes, apoptosis ORFs and mitotic comparators (null = activity-matched random ORFs against the same target; `frac_null_ge_obs` is the fraction of the null at or above the observed cosine):\n")
A(mdtable(D2b, 3))

A("\n## D3. Decomposition of the drug axis\n")
A(f"Axis direction w = frozen coefficients (raw units) multiplied by the median plate negcon MAD of each feature on ORF plates, so that w acts on z profiles. Low-count direction = per-feature regression slope of z on negated count-z over all ORF treatment wells ({int(okc.sum()):,} wells). Apoptosis direction = mean consensus profile of FADD, FASLG, CASP8, TNFRSF10B.\n")
A(mdtable(D3_axis[["quantity", "value", "note"]], 4))
A("\nCosine of axis w with each apoptosis ORF consensus: " + ", ".join(f"{g} {v:.3f}" for g, v in cos_ap_each.items()) + ".\n")
A("Inducer compound consensus profiles against the apoptosis-ORF direction, low-count direction and the axis:\n")
A(mdtable(D3c, 3))
A("\nClass profile cosine to apoptosis direction versus activity-matched random ORFs (cosine of the class profile to each random ORF consensus):\n")
A(mdtable(D3n, 3))

A("\n## D4. Gene-anchored neighbourhood (description only, circular)\n")
A(f"**{TAG}; circular risk:** CDKN1A and CDKN1B were the anchors, and CellAge status was visible in the unblinded main analysis. Query = mean of the unit consensus profiles of CDKN1A (both reagents averaged) and CDKN1B; ranking by cosine over {len(genes):,} ORF genes; the two anchors are excluded. Active = any reagent with p(mAP) <= 0.01 against the structure-matched null (q_min column holds the minimum nominal p).\n")
A(mdtable(top50[["nn_rank", "symbol", "cos_to_CDKN1A_CDKN1B_mean", "cellage", "mAP_max", "q_min", "count_z", "log_count_change", "main_axis_score", "rank_main_axis"]], 3))
A("\nCellAge enrichment of the top 50 (Fisher exact, one-sided, versus the rest of the background; background rows exclude the 50):\n")
A(mdtable(D4e, 4))
A(f"\nRandom-query null: for {D4null['n_random_queries']} random pairs of active genes the top-50 neighbours contain a mean of {D4null['null_mean']:.2f} CellAge Induces genes (95th percentile {D4null['null_p95']:.0f}, max {D4null['null_max']}); the observed count is {D4null['obs_induces_in_top50']}; fraction of random queries at or above it {D4null['frac_null_ge_obs']:.3f}.\n")

A("## D5. Interpretable single features\n")
A(f"Features present among the 614 matching AreaShape area/perimeter/form factor: {', '.join(present_area) if present_area else 'none'}. **Not present** (no Area or FormFactor feature of any compartment): {', '.join(requested_absent)}. Present interpretable features used ({len(interp)}): AreaShape (non-Zernike), DNA intensity and child counts, listed in `d5_interpretable_features_long.tsv`. Cell count effect comes from all_cell_counts (log count change vs plate negcon median, and count z = robust z of log count).\n")
A("Consensus z (median over wells, per-plate negcon re-centred) of selected features; percentile columns in the long table. A larger value means larger than negcon.\n")
sel_feats = [f for f in ["Cytoplasm_AreaShape_Perimeter", "Nuclei_AreaShape_Perimeter", "Cytoplasm_AreaShape_Compactness", "Nuclei_AreaShape_Compactness", "Cells_AreaShape_Solidity",
                         "Cells_AreaShape_Eccentricity", "Cells_Intensity_MedianIntensity_DNA", "Cytoplasm_Intensity_IntegratedIntensity_DNA", "Cytoplasm_Intensity_MaxIntensity_DNA",
                         "Nuclei_Intensity_MADIntensity_DNA", "Cells_Intensity_MADIntensity_DNA"] if f in FEATS]
short = {f: f.replace("_AreaShape_", ".Shape.").replace("_Intensity_", ".Int.").replace("Intensity_", "").replace("Cytoplasm", "Cyto").replace("Nuclei", "Nuc") for f in sel_feats}
t = D5w[["gene", "jcp"] + sel_feats + ["count_z", "log_count_change", "mAP_pctile", "main_axis_score"]].rename(columns=short)
A(mdtable(t, 2))
A(f"\nSanity: Spearman correlation across ORF reagents between (w . consensus z, wellpos-corrected profiles) and the main-analysis primary axis score is {rho_chk:.3f} (approximate; plate scales differ).\n")

def _g(gene, col):
    return D1.loc[D1.gene == gene, col].tolist()
_d4i = D4e[(D4e.background == "all other ORF genes") & (D4e.effect == "Induces")].iloc[0]
KEY = ["## Key numbers (all from the tables below)\n",
       f"- D1: CDKN2A mAP percentile {_g('CDKN2A','mAP_pctile')[0]:.1f}, distance percentile {_g('CDKN2A','dist_pctile')[0]:.1f}, p vs structure-matched null {_g('CDKN2A','p_mAP')[0]:.3f}. CDKN1A (two reagents) mAP percentile {', '.join(f'{x:.1f}' for x in _g('CDKN1A','mAP_pctile'))}, distance percentile {', '.join(f'{x:.1f}' for x in _g('CDKN1A','dist_pctile'))}; CDKN1B {_g('CDKN1B','mAP_pctile')[0]:.1f} / {_g('CDKN1B','dist_pctile')[0]:.1f}; TP53 {_g('TP53','mAP_pctile')[0]:.1f} / {_g('TP53','dist_pctile')[0]:.1f}; RB1 {_g('RB1','mAP_pctile')[0]:.1f} / {_g('RB1','dist_pctile')[0]:.1f}. Distinguishable from controls: {100*f95:.1f}% above null p95 (5% expected), estimated true fraction {100*pi1:.1f}% (mAP) or {100*pi1d:.1f}% (distance).",
       f"- D2: mean of six pairwise cosines among CDKN1A r1, CDKN1A r2, CDKN1B, TP53 = {D2_joint['obs_mean_cos']:.3f} vs activity-matched null {D2_joint['null_mean']:.3f} (p {D2_joint['p']:.4f}); the three CDKN1A/CDKN1B profiles are mutually similar (cosines {D2a.loc[~D2a.pair.str.contains('TP53'),'cosine'].min():.2f} to {D2a.loc[~D2a.pair.str.contains('TP53'),'cosine'].max():.2f}), TP53 is not similar to any of them (cosines {D2a.loc[D2a.pair.str.contains('TP53'),'cosine'].min():.2f} to {D2a.loc[D2a.pair.str.contains('TP53'),'cosine'].max():.2f}). Mean arrest profile vs all 13 inducers: cosine {D2b[(D2b.arrest_profile.str.startswith('mean'))&(D2b.target=='all 13 inducers')].cosine.iloc[0]:.3f}; vs apoptosis ORFs {D2b[(D2b.arrest_profile.str.startswith('mean'))&(D2b.target.str.startswith('apoptosis'))].cosine.iloc[0]:.3f}.",
       f"- D3: cosine of the drug axis with the apoptosis-ORF direction {cos_w_a:.3f} (cos^2 {cos_w_a**2:.4f}), with the low-count direction {cos_w_c:.3f} (cos^2 {cos_w_c**2:.4f}); inducer class profiles have cosine with the apoptosis direction of {', '.join(f'{c} {cosv(class_prof[c], avec):.3f}' for c in sc.CLASSES)}.",
       f"- D4: top-50 neighbours of mean(CDKN1A, CDKN1B) contain {obs_i} CellAge Induces genes ({100*_d4i['top_frac']:.1f}% vs {100*_d4i['bg_frac']:.1f}% background; Fisher one-sided p {_d4i['p_greater']:.3f}); random active-gene queries give a mean of {D4null['null_mean']:.2f} (fraction of random queries at or above the observed count {D4null['frac_null_ge_obs']:.3f}). Circular and exploratory.",
       f"- D5: no Area or FormFactor feature in the 614; present: {', '.join(present_area)}, plus other AreaShape and DNA intensity features (see D5).\n"]
L[2:2] = KEY
SENS = W + "/nowp/out"
if WELLPOS and os.path.exists(SENS + "/d3_axis_decomposition.tsv"):
    A("\n## Sensitivity: no well-position correction (`WELLPOS=0 python3 diagnostics.py <dir>`, outputs in `sensitivity_no_wellpos/`)\n")
    sj = json.load(open(SENS + "/summary.json"))
    _nm = float(re.search(r"null k 5 n \d+ mean AP null ([0-9.]+)", open(SENS + "/../run.log").read()).group(1))
    _rm = float(pd.read_csv(SENS + "/d1_orf_reagent_activity.tsv", sep="\t", comment="#")["mAP"].median())
    A(f"Without the correction the reproduction of the main-analysis axis score from consensus profiles is Spearman {sj['rho_chk']:.3f} (with the correction {rho_chk:.3f}), so the well-position correction changes what the frozen axis reads on ORF reagents; D3 axis numbers are therefore given for both versions. Without the correction replicate wells share a position effect and the structure-matched null mAP is {_nm:.3f} (mean) against a median real-reagent mAP of {_rm:.3f}; D2 joint mean cosine {sj['D2_joint']['obs_mean_cos']:.3f} vs matched null {sj['D2_joint']['null_mean']:.3f} (p {sj['D2_joint']['p']:.4f}); D4 Induces in top 50 {sj['D4null']['obs_induces_in_top50']} (random-query null mean {sj['D4null']['null_mean']:.2f}).\n")
    d3s = pd.read_csv(SENS + "/d3_axis_decomposition.tsv", sep="\t", comment="#")
    d3m = D3_axis[["quantity", "value"]].merge(d3s[["quantity", "value"]], on="quantity", suffixes=("_with_wellpos", "_no_wellpos"))
    A(mdtable(d3m, 4))
    d1s = pd.read_csv(SENS + "/d1_selected_genes.tsv", sep="\t", comment="#")
    d1m = D1[["gene", "jcp", "mAP_pctile", "dist_pctile"]].merge(d1s[["jcp", "mAP_pctile", "dist_pctile"]], on="jcp", suffixes=("_with_wellpos", "_no_wellpos"))
    A("\nD1 percentiles with and without the correction:\n")
    A(mdtable(d1m, 2))
open(OUT + "/diagnostics_report.md", "w").write("\n".join(L) + "\n")
json.dump(dict(frac_active_mAP=frac_active, frac_active_dist=frac_active_dist, n_reagents=len(R), D2_joint=D2_joint, D4null=D4null,
               cos_w_a=cos_w_a, cos_w_c=cos_w_c, r2_span=r2_span, rho_chk=rho_chk), open(OUT + "/summary.json", "w"), indent=1)
# label every output file
for fn in os.listdir(OUT):
    pth = OUT + "/" + fn
    if fn.endswith(".tsv"):
        txt = open(pth).read()
        if not txt.startswith("# " + TAG):
            open(pth, "w").write("# " + TAG + " (read with comment='#')\n" + txt)
    elif fn.endswith(".json"):
        d = json.load(open(pth))
        if isinstance(d, dict) and "label" not in d:
            d["label"] = TAG
            json.dump(d, open(pth, "w"), indent=1)
open(OUT + "/provenance.txt", "w").write(f"{TAG}\nWELLPOS={WELLPOS} CLIP={CLIP} SEED={SEED} wells={len(mm)} ORF reagents={len(R)} negcon pseudo-reagent groups={len(ngroups)}\nprofiles: {PQ}\n")
log("DONE")
