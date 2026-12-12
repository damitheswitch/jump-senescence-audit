"""Route A (06_Preregistration_RouteA.md): direction-based arrest-state map in JUMP.

Usage: python3 routeA.py --phase freeze [--work DIR]   builds the exclusion list, activity tables and the reference
                                                       directions a, d, c, a*; computes NO arrest-state score.
       python3 routeA.py --phase score                 (Phase 2, not implemented yet; verifies the freeze first)

Outputs of the freeze phase are written to <work>/out and then copied to results/routeA (network mount: written once).
Shared pieces live in slam_common.py (Route A section at the end of that file).
"""
import argparse, glob, hashlib, inspect, json, os, re, sys, time
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy.stats import spearmanr, rankdata

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import slam_common as sc

T0 = time.time()
ROOT = "/mnt/project-files/Ageing Research Project/JUMP_Senescence_Morphology"
META = ROOT + "/meta/jump_metadata"
RES = ROOT + "/results"
PQ = "/tmp/claude-0/-home-user/569e1dae-bb02-5021-ae58-4f2b974d9a3d/scratchpad/jump_profiles/all_v1.0b_featselect.parquet"
DEFAULT_WORK = "/tmp/claude-0/-home-user/569e1dae-bb02-5021-ae58-4f2b974d9a3d/scratchpad/routeA_work"
EXPECT_PQ = "b46fe912de28128d13c7ab2b2ff68cc0c80fd1b41941a7e7520e51c0ac8f965c"
CODE_DIR = os.path.dirname(os.path.abspath(__file__))

# section 2: the 4 object-count proxy features are removed (614 -> 610)
COUNT_PROXY = ["Cells_Children_Cytoplasm_Count", "Cells_Parent_CellsIncludingEdges",
               "Nuclei_Children_Cytoplasm_Count", "Nuclei_Parent_NucleiIncludingEdges"]
H1_GENES = ["CDKN1A", "CDKN2A", "CDKN1B", "TP53"]
APOP = ["FADD", "FASLG", "CASP8", "TNFRSF10B"]
ARREST_GENES = ["CDKN1A", "CDKN1B"]          # a = CDKN1A reagent 1, CDKN1A reagent 2, CDKN1B
EXTRA_EXCLUDED = ["RB1"]
ACTIVE_P = 0.01
CLIP = sc.ROUTEA_CLIP
SEED = sc.ROUTEA_SEED
N_PERM_NOTE = "no permutations in the freeze phase"
OLD_AXIS_CDK46 = {"palbociclib", "abemaciclib", "ribociclib"}   # trained the old axis, excluded from HA2


def log(*a):
    print(f"[{time.time() - T0:7.1f}s]", *a, flush=True)


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(1 << 24), b""):
            h.update(blk)
    return h.hexdigest()


# ------------------------------------------------------------------ section 3: exclusion list
def md_table_after_heading(md_path, heading_prefix, column):
    """Values of `column` in the first markdown table that follows the heading starting with heading_prefix."""
    lines = open(md_path).read().splitlines()
    i = next(k for k, l in enumerate(lines) if l.startswith(heading_prefix))
    while not lines[i].startswith("|"):
        i += 1
    hdr = [x.strip() for x in lines[i].strip().strip("|").split("|")]
    col = hdr.index(column)
    out = []
    i += 2
    while i < len(lines) and lines[i].startswith("|"):
        out.append(lines[i].strip().strip("|").split("|")[col].strip())
        i += 1
    return out


def build_exclusion_list():
    """Union per section 3, with a provenance column for each gene. Returns dict gene -> sorted list of sources."""
    src = {}

    def add(genes, tag):
        for g in genes:
            g = str(g).strip()
            if g and g.lower() not in ("nan", "na", "none"):
                src.setdefault(g, set()).add(tag)

    add(H1_GENES, "H1 gene")
    add(EXTRA_EXCLUDED, "RB1")
    mr = RES + "/main/main_report.md"
    orf30 = md_table_after_heading(mr, "## Top 30 ORF genes", "symbol")
    cri30 = md_table_after_heading(mr, "## Top 30 CRISPR genes", "symbol")
    assert len(orf30) == 30 and len(cri30) == 30, (len(orf30), len(cri30))
    add(orf30, "main_report top30 ORF")
    add(cri30, "main_report top30 CRISPR")
    d1 = pd.read_csv(RES + "/diagnostics/d1_selected_genes.tsv", sep="\t", comment="#")
    add(d1["gene"], "d1_selected_genes")
    d4 = pd.read_csv(RES + "/diagnostics/d4_top50_neighbours.tsv", sep="\t", comment="#")
    assert len(d4) == 50
    add(d4["symbol"], "d4_top50_neighbours")
    add(APOP, "apoptosis reference")
    return {g: sorted(v) for g, v in sorted(src.items())}


# ------------------------------------------------------------------ data preparation
def load_meta():
    m = pq.read_table(PQ, columns=["Metadata_Source", "Metadata_Plate", "Metadata_Well", "Metadata_JCP2022"]).to_pandas()
    m["row"] = np.arange(len(m))
    pl = pd.read_csv(META + "/plate.csv.gz")[["Metadata_Source", "Metadata_Plate", "Metadata_PlateType", "Metadata_Batch"]]
    m = m.merge(pl, on=["Metadata_Source", "Metadata_Plate"], how="left")
    assert m["Metadata_PlateType"].notna().all() and m["row"].is_monotonic_increasing
    return m


def prepare(ptype, m, feats, ref_table, wellpos=True):
    """Per-plate robust z (+ well-position correction), reagent groups, negcon groups for one plate type.
    ref_table: DataFrame(jcp, symbol) of treatment reagents of this plate type."""
    sel = np.flatnonzero((m["Metadata_PlateType"] == ptype).values)
    mm = pd.DataFrame({"plate": m["Metadata_Source"].values[sel] + "|" + m["Metadata_Plate"].values[sel],
                       "jcp": m["Metadata_JCP2022"].values[sel], "ptype": ptype,
                       "plate_id": m["Metadata_Plate"].values[sel], "well": m["Metadata_Well"].values[sel],
                       "batch": m["Metadata_Batch"].values[sel]})
    mm = sc.add_control_flags(mm)
    X = sc.read_feature_rows(PQ, sel, feats)
    X = np.nan_to_num(X, nan=0.0)
    cc = pd.read_csv(META + "/all_cell_counts.csv.gz").drop_duplicates(["Metadata_Plate", "Metadata_Well"]).rename(
        columns={"Metadata_Plate": "plate_id", "Metadata_Well": "well"})
    n0 = len(mm)
    mm = mm.merge(cc, on=["plate_id", "well"], how="left")
    assert len(mm) == n0
    mm["logcount"] = np.log(mm["Metadata_Count_Cells"].where(mm["Metadata_Count_Cells"] > 0))
    neg = mm["negctrl"].values.astype(bool)
    nm = mm[neg].groupby("pc")["logcount"].median()
    mm["lfc_count"] = mm["logcount"] - mm["pc"].map(nm)
    Z, bad = sc.plate_robust_z(X, mm["pc"].values, neg)
    del X
    log(ptype, "wells", len(mm), "negcon", int(neg.sum()), "wells on plates with <2 negcon:", int(bad.sum()))

    trt = mm["jcp"].isin(ref_table["jcp"]).values & ~neg & ~bad
    iO = np.flatnonzero(trt)
    iN = np.flatnonzero(neg & ~bad)
    groups = pd.Series(np.arange(len(iO))).groupby(mm["jcp"].values[iO]).apply(lambda s: s.values)
    reag = list(groups.index)
    kk = np.array([len(groups[r]) for r in reag])
    plate_of = mm["plate"].values
    SEP = ";;"   # plate keys already contain "|"
    reag_plates = {r: SEP.join(sorted(set(plate_of[iO[groups[r]]]))) for r in reag}
    tup = pd.DataFrame({"plate": [p for r in reag for p in reag_plates[r].split(SEP)],
                        "tup": [reag_plates[r] for r in reag for _ in reag_plates[r].split(SEP)]})
    plate_set = tup.groupby("plate")["tup"].agg(lambda s: s.mode().iloc[0])
    mm["plateset"] = mm["plate"].map(plate_set)
    mm["plateset"] = mm["plateset"].fillna("none").astype(str)
    # layout check: do replicate wells of a reagent sit at one well position, and do plate layouts repeat?
    jw = pd.DataFrame({"jcp": mm["jcp"].values[iO], "well": mm["well"].values[iO], "plate": plate_of[iO]})
    wells_per = jw.groupby("jcp")["well"].nunique()
    lay = jw.groupby("plate").apply(lambda d: hash(tuple(sorted(zip(d["well"], d["jcp"])))))
    layout = dict(n_plates=int(len(lay)), n_distinct_plate_layouts=int(lay.nunique()),
                  frac_reagents_single_well_position=float((wells_per == 1).mean()),
                  n_reagent_plate_sets=int(pd.Series(list(reag_plates.values())).nunique()),
                  n_reagents=int(len(reag)), n_batches=int(mm["batch"].nunique()))
    log(ptype, "layout check", layout)
    if wellpos:
        oi = np.flatnonzero(~bad)
        Zc = sc.wellpos_correct(Z, oi, mm["batch"].values, mm["well"].values, mm["plateset"].values, mm["pc"].values, neg)
        Z = Zc
        log(ptype, "well-position correction applied")
    Z = np.clip(Z, -CLIP, CLIP).astype(np.float32)
    return dict(mm=mm, Z=Z, iO=iO, iN=iN, groups=groups, reag=reag, kk=kk, layout=layout, ptype=ptype,
                sym=dict(zip(ref_table.jcp, ref_table.symbol)))


def pseudo_groups(P, rng):
    """Structure-matched negative-control pseudo-reagents.
    ORF: negcon wells sharing (plate set, well position, negcon id), as in diagnostics.py.
    CRISPR (replicates sit at one well position on 5 plates of different runs): negcon wells sharing
    (well position, negcon id) are shuffled with a seeded generator and cut into chunks of 5 wells."""
    mm, iN = P["mm"], P["iN"]
    wells = mm["well"].astype(str).values[iN]
    jcp = mm["jcp"].astype(str).values[iN]
    out = []
    if P["ptype"] == "ORF":
        key = mm["plateset"].astype(str).values[iN] + "|" + wells + "|" + jcp
        for g in pd.Series(np.arange(len(iN))).groupby(key).apply(lambda s: s.values):
            if len(g) >= 4:
                out.append(g)
    else:
        key = wells + "|" + jcp
        for g in pd.Series(np.arange(len(iN))).groupby(key).apply(lambda s: s.values):
            g = rng.permutation(g)
            for s in range(0, len(g), 5):
                ch = g[s:s + 5]
                if len(ch) >= 4:
                    out.append(ch)
    return out


def activity(P, rng):
    """Reagent consensus (median z), mAP vs negcon wells, structure-matched null, active flag (p <= 0.01)."""
    Z, mm, iO, iN, groups, reag, kk = P["Z"], P["mm"], P["iO"], P["iN"], P["groups"], P["reag"], P["kk"]
    ZO, ZN = sc.unit(Z[iO]), sc.unit(Z[iN])
    with np.errstate(all="ignore"):
        mapv = sc.reagent_map(ZO, ZN, [groups[r] for r in reag])   # NaN for single-well reagents
    cons = np.array([np.median(Z[iO[groups[r]]], axis=0) for r in reag])
    ng = pseudo_groups(P, rng)
    negid = mm["jcp"].values[iN]
    nm_a = sc.pseudo_reagent_map(ZN, ng, negid)
    nk_a = np.array([len(g) for g in ng])
    log(P["ptype"], "pseudo-reagent groups", len(ng), "sizes", pd.Series(nk_a).value_counts().to_dict())
    null_map = {}
    for k in sorted(set(kk)):
        s = nk_a == k
        if s.sum() < 100:
            s = nk_a >= 4
        null_map[k] = nm_a[s]
    ok = kk >= 2          # replicate retrieval needs at least 2 wells; single-well reagents are never active
    p_map = np.full(len(kk), np.nan)
    p_map[ok] = sc.null_p(null_map, kk[ok], mapv[ok])
    R = pd.DataFrame({"jcp": reag, "symbol": [P["sym"].get(r) for r in reag], "n_wells": kk, "mAP": mapv, "p_mAP": p_map,
                      "q_mAP": np.nan})
    R.loc[ok, "q_mAP"] = sc.bh_adjust(p_map[ok])
    R["active"] = (R["p_mAP"] <= ACTIVE_P).fillna(False).astype(bool)
    R["mAP_pctile"] = 100 * rankdata(R["mAP"]) / len(R)
    R["dist_from_negcon"] = np.linalg.norm(cons, axis=1)
    lc = mm.iloc[iO].groupby("jcp")["lfc_count"].median().rename("log_count_change")
    R = R.merge(lc, left_on="jcp", right_index=True, how="left")
    return R, cons, dict(n_pseudo=len(ng), null_p95_k5=float(np.percentile(null_map[5], 95)) if 5 in null_map else None)


# ------------------------------------------------------------------ HA2 availability (metadata only, no scoring)
def cdk_availability(m):
    ann = pd.read_csv(META + "/compound_rephub_annot_full.csv.gz")
    cmpd = pd.read_csv(META + "/compound.csv.gz")[["Metadata_JCP2022", "Metadata_InChIKey"]]
    ann = ann.copy()
    ann["moa"] = ann["moa"].fillna("")
    cdk = ann[ann["moa"].str.contains("CDK inhibitor", regex=False)]
    cdk_ex = cdk[cdk["pert_iname"].str.lower().isin(OLD_AXIS_CDK46)]
    cdk_use = cdk[~cdk["pert_iname"].str.lower().isin(OLD_AXIS_CDK46)]
    j = cmpd.merge(ann[["InChIKey", "pert_iname", "moa"]], left_on="Metadata_InChIKey", right_on="InChIKey", how="inner")
    pt = m["Metadata_PlateType"].values
    comp_rows = m[np.isin(pt, ["COMPOUND", "TARGET2"]) & (m["Metadata_JCP2022"].values != sc.DMSO_ID)]
    nw = comp_rows.groupby("Metadata_JCP2022").size()
    j["n_wells"] = j["Metadata_JCP2022"].map(nw).fillna(0).astype(int)
    j["is_cdk"] = j["moa"].fillna("").str.contains("CDK inhibitor", regex=False)
    j["old_axis"] = j["pert_iname"].str.lower().isin(OLD_AXIS_CDK46)
    have = j[(j["n_wells"] > 0)]
    cdk_have = have[have["is_cdk"] & ~have["old_axis"]].sort_values("pert_iname")
    noncdk_have = have[~have["is_cdk"]]
    out = dict(
        n_cdk_in_hub=int(cdk["pert_iname"].nunique()), n_cdk_excluded_old_axis=int(cdk_ex["pert_iname"].nunique()),
        n_cdk_after_exclusion_in_hub=int(cdk_use["pert_iname"].nunique()),
        n_cdk_with_profiles=int(cdk_have["Metadata_JCP2022"].nunique()),
        cdk_with_profiles=[f"{r.pert_iname} ({r.Metadata_JCP2022}, {r.n_wells} wells)" for r in cdk_have.itertuples()],
        cdk_in_hub_without_profiles=sorted(set(cdk_use["pert_iname"]) - set(cdk_have["pert_iname"])),
        n_noncdk_annotated_with_profiles=int(noncdk_have["Metadata_JCP2022"].nunique()),
        n_compounds_with_profiles_total=int(nw.shape[0]),
        note="compound activity (mAP vs DMSO) is NOT computed in the freeze phase; pool sizes are before the activity filter")
    return out, cdk_have


# ------------------------------------------------------------------ freeze phase
def freeze(work):
    out_dir = work + "/out"
    os.makedirs(out_dir, exist_ok=True)
    rng = np.random.default_rng(SEED)
    assert sha(PQ) == EXPECT_PQ, "profile sha256 mismatch"

    excl = build_exclusion_list()
    ex_txt = out_dir + "/exclusion_list.txt"
    with open(ex_txt, "w") as f:
        f.write("# Route A exclusion list (06_Preregistration_RouteA.md section 3). One gene symbol per line, sorted.\n")
        f.write("# Never usable as test genes. Provenance is in exclusion_list_sources.tsv.\n")
        for g in excl:
            f.write(g + "\n")
    pd.DataFrame([(g, "; ".join(s)) for g, s in excl.items()], columns=["gene", "sources"]).to_csv(
        out_dir + "/exclusion_list_sources.tsv", sep="\t", index=False)
    log("exclusion list", len(excl), "genes")

    pf = pq.ParquetFile(PQ)
    feats614 = [n for n in pf.schema_arrow.names if not n.startswith("Metadata_")]
    assert len(feats614) == 614 and all(c in feats614 for c in COUNT_PROXY)
    feats = [f for f in feats614 if f not in COUNT_PROXY]
    assert len(feats) == 610
    m = load_meta()

    orf = pd.read_csv(META + "/orf.csv.gz")
    orf = orf[orf["Metadata_pert_type"] == "trt"][["Metadata_JCP2022", "Metadata_Symbol"]].rename(
        columns={"Metadata_JCP2022": "jcp", "Metadata_Symbol": "symbol"})
    cri = pd.read_csv(META + "/crispr.csv.gz")[["Metadata_JCP2022", "Metadata_Symbol"]].rename(
        columns={"Metadata_JCP2022": "jcp", "Metadata_Symbol": "symbol"})
    cri = cri[~cri["jcp"].isin(sc.CRISPR_NEG)]

    res = {}
    for ptype, ref in (("ORF", orf), ("CRISPR", cri)):
        P = prepare(ptype, m, feats, ref)
        R, cons, ainfo = activity(P, rng)
        res[ptype] = dict(P_layout=P["layout"], R=R, cons=cons, ainfo=ainfo, reag=P["reag"])
        R.to_csv(out_dir + f"/activity_{ptype.lower()}.tsv", sep="\t", index=False)
        log(ptype, "reagents", len(R), "active", int(R["active"].sum()), ainfo)
        del P

    # ---- section 4 directions (training: excluded genes only for a and d)
    R, cons = res["ORF"]["R"], res["ORF"]["cons"]
    rid = {r: i for i, r in enumerate(res["ORF"]["reag"])}
    sym_idx = R.groupby("symbol").indices
    cdkn1a = [R["jcp"].iloc[i] for i in sym_idx["CDKN1A"]]
    assert len(cdkn1a) == 2, cdkn1a
    cdkn1b = [R["jcp"].iloc[i] for i in sym_idx["CDKN1B"]]
    assert len(cdkn1b) == 1
    a_prof = np.mean([cons[rid[r]] for r in cdkn1a + cdkn1b], axis=0)
    gene_prof = {}
    for g in APOP:
        ids = [R["jcp"].iloc[i] for i in sym_idx[g]]
        assert len(ids) >= 1
        gene_prof[g] = cons[[rid[r] for r in ids]].mean(0)
    d_prof = np.mean([gene_prof[g] for g in APOP], axis=0)
    act = R["active"].values & np.isfinite(R["log_count_change"].values)
    lcc = R["log_count_change"].values
    rho = np.array([spearmanr(cons[act, j], lcc[act])[0] for j in range(cons.shape[1])])
    assert np.isfinite(rho).all()
    a, d, c = sc.unit(a_prof), sc.unit(d_prof), sc.unit(rho)
    a_star, a_star_norm = sc.orthogonalise(a, d, c)
    assert abs(a_star @ d) < 1e-10 and abs(a_star @ c) < 1e-10
    dirs = pd.DataFrame({"feature": feats, "a": a, "d": d, "c": c, "a_star": a_star})
    dirs.to_csv(out_dir + "/reference_directions.tsv", sep="\t", index=False, float_format="%.12g")
    log("directions: cos(a,d)", sc.cosv(a, d), "cos(a,c)", sc.cosv(a, c), "cos(d,c)", sc.cosv(d, c), "|a*|", a_star_norm)

    # ---- counts
    Ro, Rc = res["ORF"]["R"], res["CRISPR"]["R"]
    exs = set(g.upper() for g in excl)
    ne_o = Ro[Ro["active"] & ~Ro["symbol"].str.upper().isin(exs)]
    ne_c = Rc[Rc["active"] & ~Rc["symbol"].str.upper().isin(exs)]
    cdk_info, _ = cdk_availability(m)
    stats = dict(
        n_features=len(feats), cos_a_d=sc.cosv(a, d), cos_a_c=sc.cosv(a, c), cos_d_c=sc.cosv(d, c),
        norm_a_star_before_renorm=a_star_norm,
        cos_astar_a=sc.cosv(a_star, a),
        n_orf_reagents=int(len(Ro)), n_orf_reagents_active=int(Ro["active"].sum()),
        n_orf_genes=int(Ro["symbol"].nunique()), n_orf_genes_active=int(Ro.loc[Ro["active"], "symbol"].nunique()),
        n_orf_active_genes_nonexcluded=int(ne_o["symbol"].nunique()),
        n_orf_active_reagents_used_for_c=int(act.sum()),
        n_crispr_reagents=int(len(Rc)), n_crispr_reagents_active=int(Rc["active"].sum()),
        n_crispr_genes_active=int(Rc.loc[Rc["active"], "symbol"].nunique()),
        n_crispr_active_genes_nonexcluded=int(ne_c["symbol"].nunique()),
        n_excluded_genes=len(excl),
        n_excluded_with_active_orf_reagent=int(Ro.loc[Ro["active"] & Ro["symbol"].str.upper().isin(exs), "symbol"].nunique()),
        orf_layout=res["ORF"]["P_layout"], crispr_layout=res["CRISPR"]["P_layout"],
        ha2=cdk_info,
        arrest_reagents=dict(CDKN1A=cdkn1a, CDKN1B=cdkn1b),
        arrest_reagent_active={r: bool(R.loc[R["jcp"] == r, "active"].iloc[0]) for r in cdkn1a + cdkn1b},
        orf_active_note="active means p_mAP <= 0.01 against the structure-matched negcon null",
        crispr_null=res["CRISPR"]["ainfo"], orf_null=res["ORF"]["ainfo"],
    )

    # ---- no arrest-state score computed
    assert sc._SCORE_CALLS[0] == 0, "freeze phase must not compute arrest-state scores"
    # the activity tables carry no score column
    for t in (Ro, Rc):
        assert not any("arrest" in c or "cos" in c for c in t.columns)

    # ---- records
    freeze_src = inspect.getsource(sys.modules[__name__].freeze) + inspect.getsource(prepare) + inspect.getsource(activity) \
        + inspect.getsource(build_exclusion_list) + inspect.getsource(pseudo_groups)
    json.dump(stats, open(out_dir + "/freeze_stats.json", "w"), indent=1)
    files = ["exclusion_list.txt", "reference_directions.tsv", "activity_orf.tsv", "activity_crispr.tsv"]
    rec = dict(
        created=time.strftime("%Y-%m-%d %H:%M:%S"), prereg="06_Preregistration_RouteA.md", profile_sha256=EXPECT_PQ,
        sha256={f: sha(out_dir + "/" + f) for f in files},
        code_sha256={"routeA.py": sha(CODE_DIR + "/routeA.py"), "slam_common.py": sha(CODE_DIR + "/slam_common.py")},
        routeA_freeze_functions_sha256=hashlib.sha256(freeze_src.encode()).hexdigest(),
        note_code_hash="routeA.py will gain the score phase after review, so its file hash will change; "
                       "routeA_freeze_functions_sha256 hashes the source of the freeze-phase functions only",
        seed=SEED, clip=CLIP, active_p=ACTIVE_P, n_features=len(feats), dropped_features=COUNT_PROXY,
        score_calls_in_freeze=sc._SCORE_CALLS[0], stats_file="freeze_stats.json")
    json.dump(rec, open(out_dir + "/freeze_record.json", "w"), indent=1)
    log("freeze record written")
    return stats, rec


# ------------------------------------------------------------------ score phase (Phase 2)
PREREG_SHA = "cc4a9efb2456da076a45c672c25fe912e5b04c8ed82a63c2ee438f39b3904ab3"
N_BOOT = 2000
ALPHA_HA1 = 0.025


def freeze_functions_hash():
    src = inspect.getsource(freeze) + inspect.getsource(prepare) + inspect.getsource(activity) \
        + inspect.getsource(build_exclusion_list) + inspect.getsource(pseudo_groups)
    return hashlib.sha256(src.encode()).hexdigest()


def verify_freeze():
    rec = json.load(open(RES + "/routeA/freeze_record.json"))
    for f, h in rec["sha256"].items():
        assert sha(RES + "/routeA/" + f) == h, f"frozen file changed: {f}"
    assert sha(CODE_DIR + "/slam_common.py") == rec["code_sha256"]["slam_common.py"], "slam_common.py changed"
    assert freeze_functions_hash() == rec["routeA_freeze_functions_sha256"], "freeze-phase functions changed"
    assert sha(ROOT + "/06_Preregistration_RouteA.md") == PREREG_SHA, "preregistration changed"
    assert sha(PQ) == EXPECT_PQ
    return rec


def mwu(pos, neg):
    """One-sided (greater) Mann-Whitney p and AUC = P(pos > neg) + 0.5 P(tie)."""
    from scipy.stats import mannwhitneyu
    pos = np.asarray(pos, float); neg = np.asarray(neg, float)
    u, p = mannwhitneyu(pos, neg, alternative="greater")
    return float(u / (len(pos) * len(neg))), float(p)


def boot_auc(pos, neg, rng, n=N_BOOT):
    pos = np.asarray(pos, float); neg = np.asarray(neg, float)
    out = np.empty(n)
    for k in range(n):
        out[k] = sc.auc_from_scores(rng.choice(pos, len(pos)), rng.choice(neg, len(neg)))
    return float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5))


def ha1_block(label, score, hit_ind, hit_inh, symbols, rng, excluded):
    """HA1, HA1b, HA1c for one score vector over the non-excluded active gene set (already filtered)."""
    score = np.asarray(score, float)
    ok = np.isfinite(score)
    score, hit_ind, hit_inh = score[ok], np.asarray(hit_ind)[ok], np.asarray(hit_inh)[ok]
    sym = np.asarray(symbols, object)[ok]
    auc, p = mwu(score[hit_ind], score[~hit_ind])
    lo, hi = boot_auc(score[hit_ind], score[~hit_ind], rng)
    auc_inh, p_inh = mwu(score[hit_inh], score[~hit_inh])
    n = len(score)
    d = np.empty(N_BOOT)
    for k in range(N_BOOT):
        ix = rng.integers(0, n, n)
        s, a_, b_ = score[ix], hit_ind[ix], hit_inh[ix]
        d[k] = sc.auc_from_scores(s[a_], s[~a_]) - sc.auc_from_scores(s[b_], s[~b_])
    fish = sc.enrichment_excluding(sym, score, hit_ind, excluded)
    return dict(label=label, n_genes=int(n), n_induces=int(hit_ind.sum()), n_inhibits=int(hit_inh.sum()),
                ha1_auc=auc, ha1_ci_lo=lo, ha1_ci_hi=hi, ha1_p=p,
                auc_inhibits=auc_inh, ha1b_diff=auc - auc_inh, ha1b_p=float((d <= 0).mean()),
                ha1b_ci_lo=float(np.percentile(d, 2.5)), ha1b_ci_hi=float(np.percentile(d, 97.5)),
                ha1c_a=fish["a"], ha1c_b=fish["b"], ha1c_c=fish["c"], ha1c_d=fish["d"], ha1c_or=fish["odds_ratio"],
                ha1c_ci_lo=fish["ci_lo"], ha1c_ci_hi=fish["ci_hi"], ha1c_p=fish["p_greater"], ha1c_n_top=fish["n_top"])


def gene_scores(R, cons, a_star):
    """Reagent cosine to a*, gene score = median over the gene's ACTIVE reagents. Only active reagents are scored."""
    act = R["active"].values
    sc_r = np.full(len(R), np.nan)
    sc_r[act] = sc.arrest_score(cons[act], a_star)
    R = R.copy()
    R["arrest_score"] = sc_r
    g = R[act & R["symbol"].notna()].groupby("symbol").agg(arrest_score=("arrest_score", "median"), n_active_reagents=("jcp", "size"),
                                                           log_count_change=("log_count_change", "median")).reset_index()
    return R, g


def compound_ha2(m, feats, a_star, cellage_unused=None):
    """HA2 on compound plates: per-plate DMSO robust z (610 features, clip +-10), consensus = median z over wells,
    score = cosine to a*, activity = median over wells of the distance from the plate DMSO mean z."""
    ann = pd.read_csv(META + "/compound_rephub_annot_full.csv.gz")
    ann = ann[ann["moa"].notna()].drop_duplicates("InChIKey")[["InChIKey", "pert_iname", "moa", "target"]]
    cmpd = pd.read_csv(META + "/compound.csv.gz", usecols=["Metadata_JCP2022", "Metadata_InChIKey"])
    cmpd = cmpd.merge(ann, left_on="Metadata_InChIKey", right_on="InChIKey", how="inner").drop_duplicates("Metadata_JCP2022")
    annotated = set(cmpd["Metadata_JCP2022"])
    pt = m["Metadata_PlateType"].values
    is_c = np.isin(pt, ["COMPOUND", "TARGET2"])
    j = m["Metadata_JCP2022"].values
    sel = np.flatnonzero(is_c & ((j == sc.DMSO_ID) | np.isin(j, list(annotated))))
    mm = pd.DataFrame({"plate": m["Metadata_Source"].values[sel] + "|" + m["Metadata_Plate"].values[sel],
                       "jcp": j[sel], "ptype": "COMPOUND"})
    mm = sc.add_control_flags(mm)
    X = np.nan_to_num(sc.read_feature_rows(PQ, sel, feats), nan=0.0)
    Z, bad = sc.plate_robust_z(X, mm["pc"].values, mm["negctrl"].values)
    del X
    Z = np.clip(Z, -CLIP, CLIP).astype(np.float32)
    keep = ~bad
    log("compound wells read", len(mm), "dropped (plate without 2 DMSO)", int(bad.sum()))
    dm = np.flatnonzero(mm["dmso"].values & keep)
    cent = pd.DataFrame(Z[dm]).groupby(mm["pc"].values[dm]).mean()
    ci = np.flatnonzero(~mm["dmso"].values & keep & np.isin(mm["pc"].values, cent.index.values))
    dist = np.empty(len(ci))
    for s in range(0, len(ci), 50000):
        ii = ci[s:s + 50000]
        C = cent.loc[mm["pc"].values[ii]].values.astype(np.float32)
        dist[s:s + 50000] = np.sqrt(((Z[ii] - C) ** 2).sum(1))
    wd = pd.DataFrame({"jcp": mm["jcp"].values[ci], "dist": dist})
    cdf = wd.groupby("jcp").agg(n_wells=("dist", "size"), activity=("dist", "median"))
    cons = pd.DataFrame(Z[ci]).groupby(mm["jcp"].values[ci]).median()
    cdf["arrest_score"] = sc.arrest_score(cons.loc[cdf.index].values, a_star)
    cdf = cdf.join(cmpd.set_index("Metadata_JCP2022")[["pert_iname", "moa", "target"]])
    cdf["is_cdk"] = cdf["moa"].str.contains("CDK inhibitor", regex=False)
    cdf["old_axis"] = cdf["pert_iname"].str.lower().isin(OLD_AXIS_CDK46)
    return cdf


def ha2_match(cdf, rng_seed=SEED):
    cdk = cdf[cdf["is_cdk"] & ~cdf["old_axis"]].sort_index()
    pool = cdf[~cdf["is_cdk"] & (cdf["n_wells"] >= 3) & (cdf.index != sc.DMSO_ID)].sort_index().copy()
    rng = np.random.default_rng(rng_seed)
    remaining = pool.copy()
    match = {}
    for k in rng.permutation(len(cdk)):
        jid = cdk.index[k]
        d = (remaining["activity"] - cdk.loc[jid, "activity"]).abs().to_numpy()
        take = np.argsort(d, kind="mergesort")[:10]
        match[jid] = remaining.index[take].tolist()
        remaining = remaining.drop(remaining.index[take])
    return cdk, pool, match


def f4(x, nd=3):
    if x is None or (isinstance(x, float) and not np.isfinite(x)):
        return "NA"
    return f"{x:.{nd}f}" if isinstance(x, (float, np.floating)) else str(x)


def score(work):
    out_dir = work + "/out_score"
    os.makedirs(out_dir, exist_ok=True)
    rec = verify_freeze()
    log("frozen files, code and preregistration verified")
    rng = np.random.default_rng(SEED)
    dirs = pd.read_csv(RES + "/routeA/reference_directions.tsv", sep="\t")
    feats614 = [n for n in pq.ParquetFile(PQ).schema_arrow.names if not n.startswith("Metadata_")]
    feats = [f for f in feats614 if f not in COUNT_PROXY]
    assert dirs["feature"].tolist() == feats
    a_star = dirs["a_star"].values.astype(float)
    assert abs(np.linalg.norm(a_star) - 1) < 1e-9
    excl = [l.strip() for l in open(RES + "/routeA/exclusion_list.txt") if l.strip() and not l.startswith("#")]
    exs = {g.upper() for g in excl}
    assert len(excl) == 113
    ca = pd.read_csv(ROOT + "/meta/cellage_genes.tsv", sep="\t")
    ca_map = dict(zip(ca["gene_symbol"], ca["senescence_effect"]))
    m = load_meta()

    orf = pd.read_csv(META + "/orf.csv.gz")
    orf = orf[orf["Metadata_pert_type"] == "trt"][["Metadata_JCP2022", "Metadata_Symbol"]].rename(
        columns={"Metadata_JCP2022": "jcp", "Metadata_Symbol": "symbol"})
    cri = pd.read_csv(META + "/crispr.csv.gz")[["Metadata_JCP2022", "Metadata_Symbol"]].rename(
        columns={"Metadata_JCP2022": "jcp", "Metadata_Symbol": "symbol"})
    cri = cri[~cri["jcp"].isin(sc.CRISPR_NEG)]
    out = {}
    old = {"ORF": pd.read_csv(RES + "/main/orf_gene_scores.tsv", sep="\t"),
           "CRISPR": pd.read_csv(RES + "/main/crispr_gene_scores.tsv", sep="\t")}

    tables = {}
    for ptype, ref, effect, wp in (("ORF", orf, "Induces", True), ("CRISPR", cri, "Inhibits", False)):
        P = prepare(ptype, m, feats, ref, wellpos=wp)
        R, cons, ainfo = activity(P, np.random.default_rng(SEED))
        del P
        frozen = pd.read_csv(RES + f"/routeA/activity_{ptype.lower()}.tsv", sep="\t")
        if ptype == "ORF":
            assert (R["jcp"].values == frozen["jcp"].values).all()
            assert (R["active"].values == frozen["active"].values).all(), "ORF active set differs from the frozen table"
            assert np.allclose(R["mAP"].values, frozen["mAP"].values, equal_nan=True)
            log("ORF activity reproduces the frozen table")
        else:
            fz = dict(zip(frozen["jcp"], frozen["active"]))
            now = dict(zip(R["jcp"], R["active"]))
            both = sum(1 for k in now if now[k] and fz.get(k, False))
            out["crispr_active_change"] = dict(frozen_with_wellpos=int(frozen["active"].sum()), plate_centred_only=int(R["active"].sum()),
                                               in_both=both)
            R.to_csv(out_dir + "/activity_crispr_platecentred.tsv", sep="\t", index=False)
            log("CRISPR active (frozen well-pos version / plate-centred only / both):", out["crispr_active_change"])
        R, g = gene_scores(R, cons, a_star)
        g["cellage"] = g["symbol"].map(ca_map).fillna("none")
        g["excluded"] = g["symbol"].str.upper().isin(exs)
        g = g.merge(old[ptype][["symbol", "primary", "count_only"]].rename(columns={"primary": "old_projection", "count_only": "count_only"}),
                    on="symbol", how="left")
        out[f"{ptype}_n_active_genes"] = int(len(g))
        out[f"{ptype}_n_excluded_active"] = int(g["excluded"].sum())
        g.to_csv(out_dir + f"/arrest_scores_{ptype.lower()}_active_genes.tsv", sep="\t", index=False)
        tables[ptype] = g

    # ---- HA1 family, ORF and HA3 (CRISPR)
    blocks = {}
    for ptype, hit_eff, other_eff in (("ORF", "Induces", "Inhibits"), ("CRISPR", "Inhibits", "Induces")):
        g = tables[ptype]
        ne = g[~g["excluded"]].reset_index(drop=True)
        log(ptype, "non-excluded active genes", len(ne), "Induces", int((ne.cellage == "Induces").sum()), "Inhibits", int((ne.cellage == "Inhibits").sum()))
        for lab, col in (("arrest-state (a*)", "arrest_score"), ("old projection axis", "old_projection"), ("count-only", "count_only")):
            r = np.random.default_rng(SEED)
            blocks[(ptype, lab)] = ha1_block(lab, ne[col].values, (ne.cellage == hit_eff).values, (ne.cellage == other_eff).values,
                                              ne["symbol"].values, r, excl)
            blocks[(ptype, lab)]["n_missing_score"] = int(ne[col].isna().sum())
        tables[ptype + "_ne"] = ne

    # ---- HA2
    cdf = compound_ha2(m, feats, a_star)
    cdk, pool, match = ha2_match(cdf)
    cs = cdk["arrest_score"].values
    ms = np.array([cdf.loc[c, "arrest_score"] for k in cdk.index for c in match[k]])
    ha2_auc = sc.auc_from_scores(cs, ms)
    ha2_ci = boot_auc(cs, ms, np.random.default_rng(SEED))
    pair = []
    for k in cdk.index:
        sk = cdk.loc[k, "arrest_score"]
        sn = np.array([cdf.loc[c, "arrest_score"] for c in match[k]])
        pair += list((sk > sn) + 0.5 * (sk == sn))
    out["HA2"] = dict(n_cdk=int(len(cdk)), n_pool=int(len(pool)), n_matched=int(len(ms)), auc=ha2_auc, ci=ha2_ci,
                      pairwise_auc=float(np.mean(pair)), n_cdk_in_hub_total=int(cdf["is_cdk"].sum()))
    rows = []
    for k in cdk.index:
        sn = np.array([cdf.loc[c, "arrest_score"] for c in match[k]])
        rows.append(dict(jcp=k, pert_iname=cdk.loc[k, "pert_iname"], moa=cdk.loc[k, "moa"], n_wells=int(cdk.loc[k, "n_wells"]),
                         activity=cdk.loc[k, "activity"], arrest_score=cdk.loc[k, "arrest_score"],
                         matched_mean_activity=float(np.mean([cdf.loc[c, "activity"] for c in match[k]])),
                         matched_mean_score=float(sn.mean()), matched_median_score=float(np.median(sn)),
                         frac_matched_below=float(((cdk.loc[k, "arrest_score"] > sn) + 0.5 * (cdk.loc[k, "arrest_score"] == sn)).mean())))
    ha2t = pd.DataFrame(rows).sort_values("arrest_score", ascending=False)
    ha2t.to_csv(out_dir + "/ha2_per_compound.tsv", sep="\t", index=False)
    mt = pd.DataFrame([(k, c, cdf.loc[c, "pert_iname"], cdf.loc[c, "activity"], cdf.loc[c, "arrest_score"]) for k in cdk.index for c in match[k]],
                      columns=["cdk_jcp", "matched_jcp", "matched_name", "matched_activity", "matched_score"])
    mt.to_csv(out_dir + "/ha2_matched_controls.tsv", sep="\t", index=False)
    cdf.to_csv(out_dir + "/compound_scores_annotated.tsv", sep="\t")

    # ---- write results
    B = pd.DataFrame([dict(modality=k[0], **v) for k, v in blocks.items()])
    B.to_csv(out_dir + "/ha1_ha3_tests.tsv", sep="\t", index=False)
    json.dump(out, open(out_dir + "/score_summary.json", "w"), indent=1, default=str)
    write_report(out_dir, blocks, tables, ha2t, out, rec)
    log("score phase done")


def top_table(ne, n=30):
    t = ne.sort_values("arrest_score", ascending=False).head(n).reset_index(drop=True)
    lines = ["| rank | symbol | arrest score | CellAge | active reagents | old projection | count-only |", "|---|---|---|---|---|---|---|"]
    for i, r in t.iterrows():
        lines.append(f"| {i + 1} | {r.symbol} | {f4(r.arrest_score)} | {r.cellage} | {int(r.n_active_reagents)} | {f4(r.old_projection, 2)} | {f4(r.count_only, 2)} |")
    return "\n".join(lines)


def write_report(out_dir, blocks, tables, ha2t, out, rec):
    o = blocks[("ORF", "arrest-state (a*)")]
    oo, oc = blocks[("ORF", "old projection axis")], blocks[("ORF", "count-only")]
    c = blocks[("CRISPR", "arrest-state (a*)")]
    ha2 = out["HA2"]
    P = lambda b: "PASS" if b else "FAIL"
    L = []
    A = L.append
    A("# Route A results (Phase 2)\n")
    A("Preregistration `06_Preregistration_RouteA.md` (sha256 " + PREREG_SHA + "). Frozen exclusion list, reference directions, ORF activity table and slam_common.py were verified by hash before scoring. One-sided alpha 0.025 for HA1 (two attempts at the same question). Scores are cosines to the frozen a*; gene score = median over the gene's active reagents; background = all non-excluded active genes of that modality.\n")
    A("Counts: ORF non-excluded active genes %d (Induces %d, Inhibits %d). CRISPR non-excluded active genes %d (Inhibits %d, Induces %d).\n" % (
        o["n_genes"], o["n_induces"], o["n_inhibits"], c["n_genes"], c["n_induces"], c["n_inhibits"]))
    A("## Verdicts\n")
    A("| hypothesis | number | rule | result |\n|---|---|---|---|")
    A(f"| HA1 (primary, ORF Induces vs rest, Mann-Whitney) | AUC {f4(o['ha1_auc'])} (95% bootstrap {f4(o['ha1_ci_lo'])} to {f4(o['ha1_ci_hi'])}), p {f4(o['ha1_p'], 4)} | p at most 0.025 | {P(o['ha1_p'] <= ALPHA_HA1)} |")
    A(f"| HA1b (AUC Induces minus AUC Inhibits) | {f4(o['ha1b_diff'])} (AUC Inhibits {f4(o['auc_inhibits'])}; 95% bootstrap {f4(o['ha1b_ci_lo'])} to {f4(o['ha1b_ci_hi'])}), one-sided p {f4(o['ha1b_p'], 4)} | p at most 0.05 | {P(o['ha1b_p'] <= 0.05)} |")
    A(f"| HA1c (Fisher, Induces in top 5%) | top {o['ha1c_n_top']}, {o['ha1c_a']} Induces; OR {f4(o['ha1c_or'], 2)} (95% {f4(o['ha1c_ci_lo'], 2)} to {f4(o['ha1c_ci_hi'], 2)}), p {f4(o['ha1c_p'], 4)} | none (descriptive) | not graded |")
    A(f"| HA2 (CDK inhibitors vs activity-matched compounds) | AUC {f4(ha2['auc'])} (95% bootstrap {f4(ha2['ci'][0])} to {f4(ha2['ci'][1])}); pairwise AUC {f4(ha2['pairwise_auc'])}; {ha2['n_cdk']} CDK inhibitors, {ha2['n_matched']} matched of a pool of {ha2['n_pool']} | AUC at least 0.65 | {P(ha2['auc'] >= 0.65)} |")
    A(f"| HA3 (CRISPR Inhibits vs rest, Mann-Whitney) | AUC {f4(c['ha1_auc'])} ({f4(c['ha1_ci_lo'])} to {f4(c['ha1_ci_hi'])}), one-sided p {f4(c['ha1_p'], 4)} | none (descriptive) | not graded |")
    A("\n## HA1 family, comparison rows (same non-excluded active ORF genes)\n")
    A("| score | n genes | missing | HA1 AUC (95%) | HA1 p | AUC Inhibits | HA1b diff, p | HA1c top-5% Induces / OR (95%) / p |\n|---|---|---|---|---|---|---|---|")
    for lab in ("arrest-state (a*)", "old projection axis", "count-only"):
        b = blocks[("ORF", lab)]
        A(f"| {lab} | {b['n_genes']} | {b['n_missing_score']} | {f4(b['ha1_auc'])} ({f4(b['ha1_ci_lo'])} to {f4(b['ha1_ci_hi'])}) | {f4(b['ha1_p'], 4)} | {f4(b['auc_inhibits'])} | {f4(b['ha1b_diff'])}, {f4(b['ha1b_p'], 4)} | {b['ha1c_a']} of {b['ha1c_n_top']} / {f4(b['ha1c_or'], 2)} ({f4(b['ha1c_ci_lo'], 2)} to {f4(b['ha1c_ci_hi'], 2)}) / {f4(b['ha1c_p'], 4)} |")
    A("\n## HA3 family, comparison rows (CRISPR, Inhibits expected high)\n")
    A("| score | n genes | missing | AUC Inhibits (95%) | p | AUC Induces | top-5% Inhibits / OR / p |\n|---|---|---|---|---|---|---|")
    for lab in ("arrest-state (a*)", "old projection axis", "count-only"):
        b = blocks[("CRISPR", lab)]
        A(f"| {lab} | {b['n_genes']} | {b['n_missing_score']} | {f4(b['ha1_auc'])} ({f4(b['ha1_ci_lo'])} to {f4(b['ha1_ci_hi'])}) | {f4(b['ha1_p'], 4)} | {f4(b['auc_inhibits'])} | {b['ha1c_a']} of {b['ha1c_n_top']} / {f4(b['ha1c_or'], 2)} / {f4(b['ha1c_p'], 4)} |")
    A("")
    cc = out["crispr_active_change"]
    A("## CRISPR preprocessing change (lead decision)\n")
    A(f"CRISPR was re-run with plate re-centring only (no well-position correction). Active reagents: {cc['plate_centred_only']} now, {cc['frozen_with_wellpos']} in the frozen table (with correction), {cc['in_both']} in both. The frozen reference directions are ORF-only and unchanged. Table: `activity_crispr_platecentred.tsv`.\n")
    A("## Top 30 non-excluded arrest-state ORF genes\n")
    A(top_table(tables["ORF_ne"]))
    A("\n## Top 30 non-excluded arrest-state CRISPR knockouts\n")
    A(top_table(tables["CRISPR_ne"]))
    A("\n## HA2 per-compound table\n")
    A("Matched mean score is the mean over the 10 activity-matched non-CDK compounds; fraction below counts matched compounds with a lower score than the CDK inhibitor.\n")
    A("| compound | wells | activity | arrest score | matched mean activity | matched mean score | fraction matched below |\n|---|---|---|---|---|---|---|")
    for r in ha2t.itertuples():
        A(f"| {r.pert_iname} | {r.n_wells} | {f4(r.activity, 2)} | {f4(r.arrest_score)} | {f4(r.matched_mean_activity, 2)} | {f4(r.matched_mean_score)} | {f4(r.frac_matched_below, 2)} |")
    A("\n## Method notes and limitations\n")
    A("- The literature-size (gene2pubmed) null was not run; the host is unreachable (proxy 403).")
    A("- HA1b is read as: AUC of Induces genes against all other genes minus AUC of Inhibits genes against all other genes, bootstrap over genes (2000 resamples, seed 20261202), one-sided.")
    A("- AUC intervals resample each group with replacement (2000 resamples, seed 20261202).")
    A("- Old projection and count-only scores are the frozen gene scores in `results/main/*_gene_scores.tsv`, restricted to the same genes. The old CRISPR table lacks PLK1 (removed in the main analysis); such genes show as missing.")
    A("- HA2 compound score: per-plate DMSO robust z on 610 features, clip +-10, median over wells, cosine to a*. Activity: median over wells of the Euclidean distance from the plate DMSO mean z. Matching greedy in a seeded random CDK-inhibitor order, 10 nearest without replacement. Only compounds with a Drug Repurposing Hub MoA were read.")
    A("- Frozen hashes verified: " + ", ".join(f"{k} {v[:12]}" for k, v in rec["sha256"].items()) + f"; slam_common.py {rec['code_sha256']['slam_common.py'][:12]}; freeze-phase function hash unchanged.")
    open(out_dir + "/routeA_report.md", "w").write("\n".join(L) + "\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--phase", choices=["freeze", "score"], required=True)
    ap.add_argument("--work", default=DEFAULT_WORK)
    args = ap.parse_args()
    if args.phase == "freeze":
        freeze(args.work)
    else:
        score(args.work)
