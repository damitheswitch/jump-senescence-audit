"""Shared code for the SLAM feasibility gate (see 03_Preregistration.md).

Everything that touches the preregistered choices lives here so that the
self-test (test_slam.py) and the real run (gate.py) use the same functions.

Frame convention: `meta` is a pandas DataFrame, one row per loaded well, aligned
with the feature matrix X (float32, n_wells x n_features). Required columns:
  plate   : unique plate key (str or int), one value per physical plate
  jcp     : perturbation id (JCP2022_xxxxxx)
  ptype   : plate type (COMPOUND, TARGET2, ORF, CRISPR)
  negctrl : bool, well is a negative control for re-centring on its plate
  dmso    : bool, well is a DMSO well (training negatives, G1 reference)
`add_control_flags` creates negctrl, dmso and pc (integer plate code).
"""
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import Pipeline
from sklearn.model_selection import GridSearchCV, GroupKFold

SEED = 20261201
C_GRID = (0.001, 0.01, 0.1, 1.0)
PER_WELL_NEG = 10
MAD_SCALE = 1.4826

DMSO_ID = "JCP2022_033924"
ORF_NEG = ("JCP2022_915128", "JCP2022_915129", "JCP2022_915130", "JCP2022_915131")
CRISPR_NEG = ("JCP2022_800001", "JCP2022_800002")
POSCON8 = {
    "AMG900": "JCP2022_037716", "dexamethasone": "JCP2022_025848",
    "FK-866": "JCP2022_046054", "LY2109761": "JCP2022_035095",
    "NVS-PAK1-1": "JCP2022_064022", "quinidine": "JCP2022_050797",
    "TC-S-7004": "JCP2022_012818", "aloxistatin": "JCP2022_085227",
}

# (name, JCP2022 id, class) in the order of the preregistration
POSITIVES = [
    ("etoposide", "JCP2022_094347", "DNA_damage"),
    ("doxorubicin", "JCP2022_063287", "DNA_damage"),
    ("10-hydroxycamptothecin", "JCP2022_028998", "DNA_damage"),
    ("9-aminocamptothecin", "JCP2022_023138", "DNA_damage"),
    ("bleomycin", "JCP2022_067004", "DNA_damage"),
    ("cisplatin", "JCP2022_073374", "DNA_damage"),
    ("mitomycin C", "JCP2022_019140", "DNA_damage"),
    ("hydroxyurea", "JCP2022_095995", "DNA_damage"),
    ("palbociclib", "JCP2022_001418", "CDK4/6"),
    ("abemaciclib", "JCP2022_092591", "CDK4/6"),
    ("ribociclib", "JCP2022_078507", "CDK4/6"),
    ("nutlin-3", "JCP2022_005677", "MDM2"),
    ("idasanutlin", "JCP2022_087049", "MDM2"),
]
COMPARATORS = [
    ("volasertib", "JCP2022_086230", "mitotic"),
    ("barasertib-HQPA", "JCP2022_076804", "mitotic"),
    ("BI-2536", "JCP2022_105442", "mitotic"),
]
CLASSES = ["DNA_damage", "CDK4/6", "MDM2"]


# ----------------------------------------------------------------- loading
def add_control_flags(meta):
    """Add negctrl (plate-type specific negative controls), dmso and pc columns."""
    meta = meta.copy()
    j = meta["jcp"].values
    pt = meta["ptype"].values
    neg = np.zeros(len(meta), bool)
    comp = np.isin(pt, ["COMPOUND", "TARGET2"])
    neg |= comp & (j == DMSO_ID)
    neg |= (pt == "ORF") & np.isin(j, ORF_NEG)
    neg |= (pt == "CRISPR") & np.isin(j, CRISPR_NEG)
    meta["negctrl"] = neg
    meta["dmso"] = (j == DMSO_ID) & comp
    meta["pc"] = pd.factorize(meta["plate"])[0]
    return meta.reset_index(drop=True)


def read_feature_rows(path, row_idx, feature_cols, chunk=64):
    """Read only the requested rows of the requested columns as float32.
    Reads column chunks and takes rows, so full-table float copies never exist."""
    import pyarrow.parquet as pq
    row_idx = np.asarray(row_idx)
    out = np.empty((len(row_idx), len(feature_cols)), dtype=np.float32)
    for s in range(0, len(feature_cols), chunk):
        cols = feature_cols[s:s + chunk]
        t = pq.read_table(path, columns=cols)
        for k, c in enumerate(cols):
            out[:, s + k] = t.column(c).to_numpy()[row_idx]
        del t
    return out


# ----------------------------------------------------------------- scoring
class Axis:
    """Fitted standardised L2 logistic axis. raw(X) equals the decision
    function on standardised features, evaluated on the unstandardised X."""

    def __init__(self, scaler, lr, C, cv_auc):
        self.mean = scaler.mean_.astype(np.float64)
        self.sd = scaler.scale_.astype(np.float64)
        self.coef_std = lr.coef_.ravel().astype(np.float64)
        self.coef_raw = (self.coef_std / self.sd).astype(np.float32)
        self.intercept_raw = float(lr.intercept_[0] - np.sum(self.coef_std * self.mean / self.sd))
        self.intercept_std = float(lr.intercept_[0])
        self.C = C
        self.cv_auc = cv_auc  # dict C -> mean inner-CV AUC

    def raw(self, X):
        return (X @ self.coef_raw).astype(np.float64) + self.intercept_raw


def fit_axis(X, y, groups, Cs=C_GRID, n_jobs=4):
    """L2 logistic regression, features standardised on the training data,
    balanced class weights, C chosen by inner 5-fold CV grouped by plate (AUC).
    Ties in AUC resolve to the smallest C (GridSearchCV order)."""
    pipe = Pipeline([("sc", StandardScaler()),
                     ("lr", LogisticRegression(class_weight="balanced", max_iter=5000))])
    gs = GridSearchCV(pipe, {"lr__C": list(Cs)}, scoring="roc_auc",
                      cv=GroupKFold(n_splits=5), refit=True, n_jobs=n_jobs)
    gs.fit(X, y, groups=groups)
    cv = {c: float(m) for c, m in zip(Cs, gs.cv_results_["mean_test_score"])}
    best = gs.best_estimator_
    return Axis(best.named_steps["sc"], best.named_steps["lr"], gs.best_params_["lr__C"], cv)


def recentre(raw, plate_codes, negmask):
    """Per plate: subtract median of that plate's negative-control wells and
    divide by their MAD * 1.4826. Plates without controls (or MAD 0) give NaN."""
    df = pd.DataFrame({"p": plate_codes, "r": raw})
    neg = df[np.asarray(negmask)]
    med = neg.groupby("p")["r"].median()
    mad = (neg["r"] - neg["p"].map(med)).abs().groupby(neg["p"]).median() * MAD_SCALE
    m = df["p"].map(med).to_numpy(dtype=np.float64)
    s = df["p"].map(mad).to_numpy(dtype=np.float64)
    s = np.where(s > 0, s, np.nan)
    return (np.asarray(raw, dtype=np.float64) - m) / s


def score_rows(axis, X, meta):
    """Per-plate re-centred decision function for every loaded well."""
    return recentre(axis.raw(X), meta["pc"].values, meta["negctrl"].values)


# ----------------------------------------------------------------- negatives
def plate_dmso_order(meta, seed=SEED):
    """One seeded random order of the DMSO wells of every plate. Taking the
    first n entries is a uniform random draw of n DMSO wells from that plate."""
    rng = np.random.default_rng(seed)
    d = np.flatnonzero(meta["dmso"].values)
    pcs = meta["pc"].values[d]
    order = {}
    for p in np.unique(pcs):  # sorted -> reproducible
        order[int(p)] = rng.permutation(d[pcs == p])
    return order


def sample_negatives(order, meta, pos_idx, per_well=PER_WELL_NEG, reserve_pcs=None, reserve_frac=0.5):
    """Plate-matched DMSO negatives: for each plate holding k positive wells,
    up to per_well*k distinct DMSO wells of that same plate. On plates listed
    in reserve_pcs (the held-out wells' plates in a fold) the first
    ceil(reserve_frac * n_dmso) wells of the plate's seeded permutation are
    reserved as the held-out DMSO reference and are never drawn."""
    pcs = meta["pc"].values[np.asarray(pos_idx)]
    reserve = set() if reserve_pcs is None else {int(p) for p in reserve_pcs}
    out = []
    for p, k in zip(*np.unique(pcs, return_counts=True)):
        o = order.get(int(p))
        if o is None:
            continue
        if int(p) in reserve:
            o = o[int(np.ceil(reserve_frac * len(o))):]
        out.append(o[:per_well * int(k)])
    return np.concatenate(out) if out else np.array([], dtype=int)


def fit_fold(X, meta, order, train_pos_idx, Cs=C_GRID, per_well=PER_WELL_NEG, test_idx=None, reserve_frac=0.5):
    """Train on the given positive wells versus their plate-matched DMSO.
    If test_idx is given, half of the DMSO wells of the held-out wells' plates
    are reserved (never trained on) so a held-out reference always exists;
    test_idx=None gives the literal sampling with no reservation.
    Returns (axis, train_idx, train_neg_idx)."""
    train_pos_idx = np.asarray(train_pos_idx)
    rp = None if test_idx is None else np.unique(meta["pc"].values[np.asarray(test_idx)])
    neg = sample_negatives(order, meta, train_pos_idx, per_well, rp, reserve_frac)
    idx = np.concatenate([train_pos_idx, neg])
    y = np.r_[np.ones(len(train_pos_idx), int), np.zeros(len(neg), int)]
    ax = fit_axis(X[idx], y, meta["plate"].values[idx], Cs)
    return ax, idx, neg


def reference_dmso(meta, test_pos_idx, train_neg_idx):
    """Plate-matched DMSO reference for held-out wells: DMSO wells on the
    held-out wells' plates that were NOT training negatives in this fold."""
    plates = np.unique(meta["pc"].values[np.asarray(test_pos_idx)])
    cand = np.flatnonzero(meta["dmso"].values & np.isin(meta["pc"].values, plates))
    return cand[~np.isin(cand, train_neg_idx)]


# ----------------------------------------------------------------- misc
def auc_from_scores(pos, neg):
    from sklearn.metrics import roc_auc_score
    pos = np.asarray(pos, float); neg = np.asarray(neg, float)
    pos = pos[~np.isnan(pos)]; neg = neg[~np.isnan(neg)]
    y = np.r_[np.ones(len(pos)), np.zeros(len(neg))]
    return float(roc_auc_score(y, np.r_[pos, neg]))


def partial_corr(a, b, z):
    """Pearson correlation of a and b after regressing each on z (with intercept)."""
    Z = np.column_stack([np.ones(len(a)), np.asarray(z, float)])
    ra = a - Z @ np.linalg.lstsq(Z, a, rcond=None)[0]
    rb = b - Z @ np.linalg.lstsq(Z, b, rcond=None)[0]
    return float(np.corrcoef(ra, rb)[0, 1])


# ----------------------------------------------------------------- main analysis (H2, H3)
import math


def top_flags(score, frac=0.05):
    """Boolean mask of the top ceil(frac*n) entries by score (NaN scores are never top).
    Ties are broken by position (stable sort)."""
    s = np.asarray(score, float)
    ok = np.isfinite(s)
    n_top = int(math.ceil(frac * ok.sum()))
    idx = np.flatnonzero(ok)
    o = idx[np.argsort(-s[idx], kind="mergesort")][:n_top]
    f = np.zeros(len(s), bool)
    f[o] = True
    return f


def table2x2(top, hit):
    top = np.asarray(top, bool); hit = np.asarray(hit, bool)
    return (int((top & hit).sum()), int((top & ~hit).sum()),
            int((~top & hit).sum()), int((~top & ~hit).sum()))


def fisher_enrichment(top, hit):
    """One-sided (greater) Fisher exact test of hit status in the top set versus the rest.
    Returns dict: a,b,c,d (top-hit, top-nonhit, rest-hit, rest-nonhit), odds_ratio (sample OR,
    Haldane 0.5 if any cell is 0), ci_lo/ci_hi (95% conditional exact interval, scipy),
    woolf_lo/woolf_hi (95% Woolf interval, Haldane if needed), p_greater."""
    from scipy.stats import fisher_exact
    from scipy.stats.contingency import odds_ratio as _or
    a, b, c, d = table2x2(top, hit)
    p = float(fisher_exact([[a, b], [c, d]], alternative="greater")[1])
    zero = min(a, b, c, d) == 0
    aa, bb, cc, dd = [x + 0.5 for x in (a, b, c, d)] if zero else (a, b, c, d)
    orr = (aa * dd) / (bb * cc)
    se = math.sqrt(1 / aa + 1 / bb + 1 / cc + 1 / dd)
    try:
        ci = _or([[a, b], [c, d]], kind="conditional").confidence_interval(0.95)
        lo, hi = float(ci.low), float(ci.high)
    except Exception:
        lo, hi = float("nan"), float("nan")
    return dict(a=a, b=b, c=c, d=d, odds_ratio=float(orr), ci_lo=lo, ci_hi=hi,
                woolf_lo=float(math.exp(math.log(orr) - 1.96 * se)),
                woolf_hi=float(math.exp(math.log(orr) + 1.96 * se)), p_greater=p)


def log_or_haldane(top, hit):
    a, b, c, d = [x + 0.5 for x in table2x2(top, hit)]
    return math.log((a * d) / (b * c))


def boot_logor_diff(top_a, top_b, hit, n_boot=2000, seed=SEED):
    """Gene-level bootstrap of log OR(top_a) - log OR(top_b) (Haldane 0.5 in every cell).
    The same resampled genes are used for both rankings; the top flags are the observed ones
    (top_a, top_b are boolean per gene). Returns dict with observed difference, 95% percentile
    interval and the fraction of resamples with difference <= 0."""
    top_a = np.asarray(top_a, bool); top_b = np.asarray(top_b, bool); hit = np.asarray(hit, bool)
    n = len(hit)
    rng = np.random.default_rng(seed)

    def lo(t, h):
        a = (t & h).sum(1) + .5; b = (t & ~h).sum(1) + .5
        c = (~t & h).sum(1) + .5; d = (~t & ~h).sum(1) + .5
        return np.log(a * d / (b * c))
    diffs = np.empty(n_boot)
    step = 200
    for s in range(0, n_boot, step):
        k = min(step, n_boot - s)
        ix = rng.integers(0, n, size=(k, n))
        diffs[s:s + k] = lo(top_a[ix], hit[ix]) - lo(top_b[ix], hit[ix])
    obs = log_or_haldane(top_a, hit) - log_or_haldane(top_b, hit)
    return dict(diff=float(obs), lo=float(np.percentile(diffs, 2.5)), hi=float(np.percentile(diffs, 97.5)),
                frac_le0=float((diffs <= 0).mean()), n_boot=n_boot)


# ----------------------------------------------------------------- Route A (06_Preregistration_RouteA.md)
# Added for Route A. Nothing above this line is changed.
ROUTEA_CLIP = 10.0
ROUTEA_SEED = 20261202
_SCORE_CALLS = [0]  # counts calls to arrest_score; the freeze phase asserts it stays 0


def unit(M):
    """Row-wise (or vector) L2 normalisation; zero rows stay zero."""
    M = np.asarray(M, dtype=np.float64) if not isinstance(M, np.ndarray) else M
    n = np.linalg.norm(M, axis=-1, keepdims=True)
    return M / np.where(n > 0, n, 1)


def cosv(a, b):
    a = np.asarray(a, float); b = np.asarray(b, float)
    return float(a @ b / (np.linalg.norm(a) * np.linalg.norm(b)))


def bh_adjust(p):
    p = np.asarray(p, float)
    n = len(p); o = np.argsort(p); q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1)


def plate_robust_z(X, plate_codes, negmask, clip=ROUTEA_CLIP):
    """Per plate and per feature: z = (x - median_neg) / (1.4826 MAD_neg), as in diagnostics.py.
    Plates with fewer than 2 negative-control wells give NaN rows. Features with MAD 0 on a plate give NaN
    for that plate and feature, set to 0 afterwards (diagnostics.py behaviour). No clipping here (see clip_z)."""
    X = np.asarray(X, dtype=np.float32)
    Z = np.full(X.shape, np.nan, dtype=np.float32)
    negmask = np.asarray(negmask, bool)
    for p in np.unique(plate_codes):
        ix = np.flatnonzero(plate_codes == p)
        ng = ix[negmask[ix]]
        if len(ng) < 2:
            continue
        med = np.median(X[ng], axis=0)
        mad = np.median(np.abs(X[ng] - med), axis=0) * MAD_SCALE
        mad = np.where(mad > 0, mad, np.nan)
        Z[ix] = (X[ix] - med) / mad
    bad_rows = np.isnan(Z).all(1)
    return np.nan_to_num(Z, nan=0.0).astype(np.float32), bad_rows


def wellpos_correct(Z, rows, batch, well, plateset, plate_codes, negmask):
    """Layout-specific well-position correction (diagnostics.py lines ~150-170).
    For wells `rows` (indices into Z): subtract the per-feature median of the wells at the same well position and
    batch that belong to OTHER plate sets (at least 3 such wells required), then re-centre each plate on the
    median of its negative-control wells. Returns a corrected copy of Z."""
    oi = np.asarray(rows)
    key = np.asarray(batch, str)[oi] + "|" + np.asarray(well, str)[oi]
    ps = np.asarray(plateset, str)[oi]
    out = Z.copy()
    for _, ix in pd.Series(np.arange(len(oi))).groupby(key).apply(lambda s: s.values).items():
        pss = ps[ix]
        for s_ in np.unique(pss):
            inn = ix[pss == s_]; oth = ix[pss != s_]
            if len(oth) >= 3:
                out[oi[inn]] = Z[oi[inn]] - np.median(Z[oi[oth]], axis=0)
    negmask = np.asarray(negmask, bool)
    pcs = np.asarray(plate_codes)
    for p in np.unique(pcs[oi]):
        ix = np.flatnonzero(pcs == p)
        ng = ix[negmask[ix]]
        if len(ng) >= 2:
            out[ix] = out[ix] - np.median(out[ng], axis=0)
    return out


def ap_from(pos_sims, neg_sims):
    """Average precision of positives ranked among negatives (diagnostics.py)."""
    ps = np.sort(pos_sims)[::-1]
    nneg_above = (neg_sims[None, :] > ps[:, None]).sum(1)
    i = np.arange(1, len(ps) + 1)
    return float(np.mean(i / (i + nneg_above)))


def reagent_map(ZU, ZNU, groups):
    """Mean AP of replicate retrieval against negative-control wells. ZU, ZNU are unit-norm rows;
    groups is a list of index arrays (one per reagent) into ZU."""
    out = []
    for ix in groups:
        Q = ZU[ix]
        Sn = Q @ ZNU.T
        Sp = Q @ Q.T
        out.append(np.mean([ap_from(np.delete(Sp[a], a), Sn[a]) for a in range(len(ix))]))
    return np.array(out)


def null_p(null_by_k, k_list, values):
    """Empirical p (1 + #null >= v)/(1 + n) using the null for each reagent's replicate count k."""
    return np.array([(1 + (null_by_k[k] >= v).sum()) / (1 + len(null_by_k[k])) for k, v in zip(k_list, values)])


def pseudo_reagent_map(ZNU, neg_groups, neg_ids):
    """Mean AP of structure-matched pseudo-reagents; negatives exclude the pseudo-reagent's own negcon id."""
    out = []
    for pick in neg_groups:
        rest = np.flatnonzero(neg_ids != neg_ids[pick[0]])
        Q = ZNU[pick]
        Sn = Q @ ZNU[rest].T
        Sp = Q @ Q.T
        out.append(np.mean([ap_from(np.delete(Sp[a], a), Sn[a]) for a in range(len(pick))]))
    return np.array(out)


def orthogonalise(a, d, c):
    """Remove the projection of a onto span(d, c) and renormalise.
    Returns (a_star unit vector, norm of the residual before renormalising for a unit a)."""
    a = np.asarray(a, float)
    Q, _ = np.linalg.qr(np.column_stack([np.asarray(d, float), np.asarray(c, float)]))
    r = a - Q @ (Q.T @ a)
    n = float(np.linalg.norm(r))
    return r / n, n


def arrest_score(profiles, a_star):
    """Arrest-state score: cosine similarity between each consensus profile (row) and a_star.
    Magnitude is ignored by construction. Rows of zero norm give NaN."""
    _SCORE_CALLS[0] += 1
    P = np.atleast_2d(np.asarray(profiles, float))
    n = np.linalg.norm(P, axis=1)
    s = (P @ (np.asarray(a_star, float) / np.linalg.norm(a_star))) / np.where(n > 0, n, np.nan)
    return s


def enrichment_excluding(symbols, score, hit, excluded, frac=0.05):
    """HA1-style test with the exclusion list enforced in code: excluded symbols are removed BEFORE the top set
    and the background are formed (so they are in neither). One-sided Fisher via fisher_enrichment.
    Returns dict(fisher..., n_removed, n_background, n_top, top_symbols)."""
    sym = np.asarray(symbols, dtype=object)
    excl = {str(x).upper() for x in excluded}
    keep = np.array([str(s).upper() not in excl for s in sym])
    score = np.asarray(score, float)[keep]
    hit = np.asarray(hit, bool)[keep]
    ks = sym[keep]
    top = top_flags(score, frac)
    res = fisher_enrichment(top, hit)
    assert not any(str(s).upper() in excl for s in ks[top])
    res.update(n_removed=int((~keep).sum()), n_background=int(keep.sum()), n_top=int(top.sum()),
               top_symbols=list(ks[top]))
    return res
