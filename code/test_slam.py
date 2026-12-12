"""Synthetic self-test for slam_common. Prints SELFTEST: PASS on success.

Simulated world: 40 compound plates, 6 inducer compounds (2 classes) with a
planted axis direction, a null compound, per-plate offsets (planted plate
effect) shifting the planted-axis coordinates, and plate-matched DMSO."""
import sys
import numpy as np
import pandas as pd
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import slam_common as sc

rng = np.random.default_rng(7)
NF = 30
axis_dir = np.zeros(NF); axis_dir[:5] = 1.0; axis_dir /= np.linalg.norm(axis_dir)
inducers = [f"JCP2022_9000{i}" for i in range(6)]
null_cmp = "JCP2022_90099"
rows, X = [], []
for p in range(40):
    plate = f"P{p:02d}"
    offset = rng.normal(0, 3.0, NF)  # planted plate effect
    # 32 DMSO wells
    for w in range(32):
        rows.append((plate, sc.DMSO_ID, "COMPOUND")); X.append(rng.normal(0, 1, NF) + offset)
    # 2 inducer wells (rotating compounds) + 1 null compound well
    for k in range(2):
        c = inducers[(2 * p + k) % 6]
        rows.append((plate, c, "COMPOUND")); X.append(rng.normal(0, 1, NF) + offset + 4.0 * axis_dir)
    rows.append((plate, null_cmp, "COMPOUND")); X.append(rng.normal(0, 1, NF) + offset)
meta = pd.DataFrame(rows, columns=["plate", "jcp", "ptype"])
X = np.array(X, dtype=np.float32)
meta = sc.add_control_flags(meta)
order = sc.plate_dmso_order(meta)

# --- 1. per-plate re-centring removes a planted plate offset and scales by MAD
raw = X @ axis_dir.astype(np.float32) + 100.0 * meta["pc"].values  # huge plate offsets
z = sc.recentre(raw, meta["pc"].values, meta["negctrl"].values)
for p in np.unique(meta["pc"]):
    m = (meta["pc"].values == p) & meta["negctrl"].values
    assert abs(np.median(z[m])) < 1e-9, "median of controls must be 0"
    mad = np.median(np.abs(z[m] - np.median(z[m]))) * sc.MAD_SCALE
    assert abs(mad - 1) < 1e-9, "scaled MAD of controls must be 1"
# a plate with a different spread: scale also removed
raw2 = raw.copy(); sel = meta["pc"].values == 3; raw2[sel] = raw2[sel] * 10
z2 = sc.recentre(raw2, meta["pc"].values, meta["negctrl"].values)
assert abs(np.std(z2[sel & meta["negctrl"].values]) - np.std(z[sel & meta["negctrl"].values])) < 1e-6
print("ok 1: re-centring")

# --- 2. plate-matched DMSO sampling
pos_idx = np.flatnonzero(meta["jcp"].isin(inducers).values)
neg = sc.sample_negatives(order, meta, pos_idx)
assert len(neg) == len(np.unique(neg)), "negatives must be distinct"
assert meta["dmso"].values[neg].all(), "negatives must be DMSO"
pp = meta["pc"].values
for p in np.unique(pp[pos_idx]):
    k = (pp[pos_idx] == p).sum()
    n = (pp[neg] == p).sum()
    assert n == min(10 * k, 32), (p, k, n)
assert set(pp[neg]) <= set(pp[pos_idx]), "negatives only from plates with positives"
assert np.array_equal(neg, sc.sample_negatives(sc.plate_dmso_order(meta), meta, pos_idx)), "reproducible"
# subset of positives -> negatives only from their plates, still capped at 10 per positive well
sub = pos_idx[:3]
nsub = sc.sample_negatives(order, meta, sub)
assert set(pp[nsub]) <= set(pp[sub]) and len(nsub) <= 10 * len(sub)
print("ok 2: plate-matched DMSO sampling")

# --- 3. leave-one-compound-out: held-out compound never in training;
#        G1a reference never in the fold's training negatives
n_pass_planted = 0
for c in inducers:
    test_idx = np.flatnonzero((meta["jcp"] == c).values)
    train_pos = np.flatnonzero(meta["jcp"].isin([i for i in inducers if i != c]).values)
    ax, idx, tneg = sc.fit_fold(X, meta, order, train_pos, test_idx=test_idx)
    assert not np.isin(test_idx, idx).any(), "held-out compound wells leaked into training"
    assert not (meta["jcp"].values[idx] == c).any(), "held-out compound id in training"
    ref = sc.reference_dmso(meta, test_idx, tneg)
    assert len(ref) > 0
    assert not np.isin(ref, idx).any(), "G1a reference DMSO was in this fold's training"
    assert not np.isin(ref, tneg).any()
    assert meta["dmso"].values[ref].all()
    assert np.isin(meta["pc"].values[ref], meta["pc"].values[test_idx]).all(), "reference must be plate-matched"
    # raw() equals the sklearn standardised decision function algebra
    s = sc.score_rows(ax, X, meta)
    thr = np.nanpercentile(s[ref], 95)
    if np.nanmedian(s[test_idx]) > thr:
        n_pass_planted += 1
assert n_pass_planted == 6, f"planted axis should generalise, got {n_pass_planted}/6"
# the null compound must NOT exceed the DMSO reference under the model
train_pos = pos_idx
ax, idx, tneg = sc.fit_fold(X, meta, order, train_pos)
null_idx = np.flatnonzero((meta["jcp"] == null_cmp).values)
s = sc.score_rows(ax, X, meta)
ref = sc.reference_dmso(meta, null_idx, tneg)
assert np.nanmedian(s[null_idx]) <= np.nanpercentile(s[ref], 95), "null compound must not pass"
assert ax.C in sc.C_GRID
# cosine of fitted axis with planted axis is high
cos = float(ax.coef_raw @ axis_dir / (np.linalg.norm(ax.coef_raw) * np.linalg.norm(axis_dir)))
assert cos > 0.7, cos
print("ok 3: leave-one-compound-out isolation, planted axis recovered (cos=%.2f)" % cos)

# --- 4. raw() reproduces the decision function exactly
from sklearn.pipeline import Pipeline  # noqa
d = ax.raw(X[:50])
manual = ((X[:50].astype(np.float64) - ax.mean) / ax.sd) @ ax.coef_std + ax.intercept_std
assert np.allclose(d, manual, atol=1e-3), np.abs(d - manual).max()
print("ok 4: decision function algebra")

# --- 5. class-out isolation (two classes, third held out)
cls = {"A": inducers[:3], "B": inducers[3:]}
for held, others in (("A", "B"), ("B", "A")):
    test_idx = np.flatnonzero(meta["jcp"].isin(cls[held]).values)
    train_pos = np.flatnonzero(meta["jcp"].isin(cls[others]).values)
    ax, idx, tneg = sc.fit_fold(X, meta, order, train_pos)
    assert not np.isin(test_idx, idx).any()
    ref = sc.reference_dmso(meta, test_idx, tneg)
    assert not np.isin(ref, idx).any()
    s = sc.score_rows(ax, X, meta)
    assert sc.auc_from_scores(s[test_idx], s[ref]) > 0.9
print("ok 5: leave-one-class-out")

# --- 6. reservation guarantees a held-out DMSO reference even when training exhausts the plate
c = inducers[0]
test_idx = np.flatnonzero((meta["jcp"] == c).values)
train_pos = np.flatnonzero(meta["jcp"].isin(inducers[1:]).values)
tneg_lit = sc.sample_negatives(order, meta, train_pos, per_well=40)
ref_lit = sc.reference_dmso(meta, test_idx, tneg_lit)
tneg_res = sc.sample_negatives(order, meta, train_pos, per_well=40, reserve_pcs=np.unique(meta["pc"].values[test_idx]))
ref_res = sc.reference_dmso(meta, test_idx, tneg_res)
n_pl = len(np.unique(meta["pc"].values[test_idx]))
assert len(ref_res) >= 16 * n_pl, (len(ref_res), n_pl)
assert not np.isin(ref_res, tneg_res).any() and meta["dmso"].values[ref_res].all()
assert len(ref_lit) < len(ref_res)
# training negatives on reserved plates never come from the reserved half
for p in np.unique(meta["pc"].values[test_idx]):
    assert not np.isin(order[int(p)][:16], tneg_res).any()
print("ok 6: reference reservation")

# --- 7. H2/H3 functions: planted enrichment detected, null not
rng = np.random.default_rng(11)
G = 4000
hit = rng.random(G) < 0.08
planted = rng.normal(0, 1, G) + 1.6 * hit          # ranking carrying hit information
null_a = rng.normal(0, 1, G)                       # ranking with none
null_b = rng.normal(0, 1, G)
t_pl, t_na, t_nb = (sc.top_flags(x) for x in (planted, null_a, null_b))
assert t_pl.sum() == int(np.ceil(0.05 * G))
f_pl = sc.fisher_enrichment(t_pl, hit)
f_na = sc.fisher_enrichment(t_na, hit)
assert f_pl["p_greater"] < 1e-6 and f_pl["ci_lo"] > 1 and f_pl["odds_ratio"] > 3, f_pl
assert f_na["ci_lo"] <= 1 <= f_na["ci_hi"] and f_na["p_greater"] > 0.05, f_na
# exact table sanity: hand-built 2x2
tt = np.array([1, 1, 1, 0, 0, 0, 0, 0], bool); hh = np.array([1, 1, 0, 1, 0, 0, 0, 0], bool)
assert sc.table2x2(tt, hh) == (2, 1, 1, 4)
# H3: planted ranking beats a null "count" ranking; null vs null difference includes 0
d1 = sc.boot_logor_diff(t_pl, t_na, hit, n_boot=400, seed=sc.SEED)
assert d1["lo"] > 0 and d1["diff"] > 0, d1
d2 = sc.boot_logor_diff(t_na, t_nb, hit, n_boot=400, seed=sc.SEED)
assert d2["lo"] <= 0 <= d2["hi"], d2
# reversed roles: count ranking carries the signal -> difference interval below or at 0 (F3 triggered)
d3 = sc.boot_logor_diff(t_na, t_pl, hit, n_boot=400, seed=sc.SEED)
assert d3["hi"] < 0, d3
assert d1["diff"] == -d3["diff"]
print("ok 7: H2/H3 planted enrichment detected, null not (OR=%.1f, diff=%.2f)" % (f_pl["odds_ratio"], d1["diff"]))

# --- 8. Route A: orthogonalisation, cosine scoring, exclusion enforced
rng = np.random.default_rng(23)
NFa = 40
a0, d0, c0 = (rng.normal(size=NFa) for _ in range(3))
a0 = sc.unit(a0 + 0.8 * d0 + 0.5 * c0)       # a arrest direction with overlap onto d and c
a_star, nrm = sc.orthogonalise(a0, sc.unit(d0), sc.unit(c0))
assert abs(np.linalg.norm(a_star) - 1) < 1e-12
assert abs(a_star @ sc.unit(d0)) < 1e-10 and abs(a_star @ sc.unit(c0)) < 1e-10, "a* must be orthogonal to d and c"
assert 0 < nrm < 1, nrm
# d and c need not be orthogonal to each other: still orthogonal to both
c1 = sc.unit(c0 + 0.6 * d0)
a_star2, _ = sc.orthogonalise(a0, sc.unit(d0), c1)
assert abs(a_star2 @ sc.unit(d0)) < 1e-10 and abs(a_star2 @ c1) < 1e-10
# a vector inside span(d, c) loses everything but the part outside it
inside = 2 * sc.unit(d0) - 3 * c1
r_in, n_in = sc.orthogonalise(inside + 1e-3 * a0, sc.unit(d0), c1)
assert abs(r_in @ sc.unit(d0)) < 1e-9
print("ok 8a: a* orthogonal to d and c")

P0 = rng.normal(size=(50, NFa))
s1 = sc.arrest_score(P0, a_star)
s2 = sc.arrest_score(P0 * 7.5, a_star)           # a scaled copy
assert np.allclose(s1, s2, atol=1e-12), "cosine score must ignore magnitude"
assert np.all(np.abs(s1) <= 1 + 1e-12)
assert abs(sc.arrest_score(a_star * 1e-6, a_star)[0] - 1) < 1e-9
big = np.vstack([a_star * 100, a_star * 0.01 + 0.5 * sc.unit(rng.normal(size=NFa))])
sb = sc.arrest_score(big, a_star)
assert sb[0] > sb[1], "an exact-direction profile outranks a noisy one regardless of magnitude"
print("ok 8b: cosine scoring ignores magnitude")

G = 400
syms = np.array([f"G{i}" for i in range(G)], dtype=object)
hit = np.zeros(G, bool); hit[:40] = True
score_x = rng.normal(size=G); score_x[hit] += 1.0
excluded = {"G0", "G1", "G2"}
score_x[[0, 1, 2]] = 100.0                         # excluded genes with the three highest scores, all hits
r_ex = sc.enrichment_excluding(syms, score_x, hit, excluded)
assert r_ex["n_removed"] == 3 and r_ex["n_background"] == G - 3
assert not (set(r_ex["top_symbols"]) & excluded), "excluded gene reached the top set"
assert r_ex["a"] + r_ex["b"] + r_ex["c"] + r_ex["d"] == G - 3, "excluded genes must be out of the background too"
# the result equals running the plain test on the pre-filtered set (excluded genes in neither group)
keep = ~np.isin(syms, list(excluded))
ref = sc.fisher_enrichment(sc.top_flags(score_x[keep]), hit[keep])
assert (ref["a"], ref["b"], ref["c"], ref["d"]) == (r_ex["a"], r_ex["b"], r_ex["c"], r_ex["d"])
# without the exclusion the three planted genes would sit in the top set
assert set(syms[sc.top_flags(score_x)]) >= excluded
# case-insensitive symbol matching
r_ci = sc.enrichment_excluding(syms, score_x, hit, {"g0", "g1", "g2"})
assert r_ci["n_removed"] == 3
print("ok 8c: exclusion enforced in the enrichment function")

print("SELFTEST: PASS")
