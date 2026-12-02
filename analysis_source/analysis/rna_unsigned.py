#!/usr/bin/env python
"""Unsigned full-resource target-response supplement; no fixed candidate selection.
Only creates unsigned_regulon_supplement. Original signed family remains untouched.
"""

from pathlib import Path
import argparse, json, hashlib, datetime, platform, ast
import numpy as np, pandas as pd
from scipy import stats, sparse

p = argparse.ArgumentParser()
p.add_argument("root")
p.add_argument("--expression-scenario", choices=["existing_QC", "design_filter"], required=True)
a = p.parse_args()
R = Path(a.root)
B = R.parent
SC = a.expression_scenario
O = R / "results/rna/unsigned_regulon_supplement" / SC
O.mkdir(parents=True, exist_ok=True)


def rd(p):
    return pd.read_csv(p, sep="\t")


def save(d, p):
    p.parent.mkdir(parents=True, exist_ok=True)
    d.to_csv(p, sep="\t", index=False, na_rep="NA")


def sha(p):
    h = hashlib.sha256()
    with Path(p).open("rb") as f:
        for block in iter(lambda: f.read(1048576), b""):
            h.update(block)
    return h.hexdigest()


def bh(x):
    x = np.asarray(x, float)
    out = np.full(len(x), np.nan)
    good = np.isfinite(x)
    if good.any():
        out[good] = stats.false_discovery_control(x[good], method="bh")
    return out


def bh_planned(x):
    return stats.false_discovery_control(np.where(np.isfinite(x), x, 1), method="bh")


from rna_model_math import fit, standard

base = Path(__file__).with_name("rna_model_math.py")


def wild(X, y, Z, observed_t, seed):
    n = len(y)
    iz = np.linalg.inv(Z.T @ Z)
    M = np.eye(n) - Z @ iz @ Z.T
    h0 = 1 - np.diag(M)
    e0 = M @ y
    rx = X @ M
    ss = (rx * rx).sum(1)
    F = len(X)
    exhaustive = n <= 11
    if exhaustive:
        W = (((np.arange(2**n)[:, None] >> np.arange(n)) & 1) * 2 - 1).T.astype(float)
    else:
        W = np.random.default_rng(seed).choice([-1.0, 1.0], size=(n, 9999))
    Y = M @ (e0[:, None] / np.sqrt(1 - h0)[:, None] * W)
    Y2 = Y * Y
    nb = Y.shape[1]
    pv = np.full(F, np.nan)
    extreme = np.full(F, np.nan)
    valid = np.zeros(F, int)
    for start in range(0, F, 128):
        sl = slice(start, start + 128)
        x = rx[sl]
        s = ss[sl]
        with np.errstate(divide="ignore", invalid="ignore"):
            h = h0[None, :] + x * x / s[:, None]
            aa = x * x / (1 - h) ** 2
            num = x @ Y
            b = num / s[:, None]
            den = aa @ Y2 - 2 * b * ((aa * x) @ Y) + b * b * np.sum(aa * x * x, axis=1)[:, None]
            tb = np.divide(num, np.sqrt(np.maximum(den, 0)), out=np.full_like(num, np.nan), where=den > 0)
        count = (abs(tb) >= abs(observed_t[sl, None]) - 1e-12).sum(1)
        valid[sl] = np.isfinite(tb).sum(1)
        good = np.isfinite(observed_t[sl]) & (s > 1e-12) & np.isfinite(tb).all(1)
        pv[sl] = np.where(good, (count + 1) / (nb + 1), np.nan)
        extreme[sl] = np.where(good, count, np.nan)
    return (
        pv,
        nb,
        ("exhaustive_Rademacher_weights_plus1" if exhaustive else "seeded_Rademacher_9999_plus1"),
        extreme,
        valid,
    )


STUDIES = ["GSE137832", "GSE184951", "GSE208639", "GSE167186"]
ENDPOINTS = ["GSE137832_1RM", "GSE184951_knee", "GSE208639_1RM", "GSE167186_legpress", "GSE167186_grip"]
rawpath = R / "resources/collectri_edge_ledger.tsv"
signpath = R / "resources/collectri_signed.tsv"
raw = rd(rawpath)
signed = rd(signpath)
sources = sorted(set(signed.source.dropna()) | set(raw.source.dropna()))
assert len(sources) == 1201
edges = raw[["source", "target"]].dropna().drop_duplicates().sort_values(["source", "target"])
groups = edges.groupby("source").target.apply(list).to_dict()
only_unsigned = sorted(set(sources) - set(signed.source))
assert len(only_unsigned) == 25
save(
    pd.DataFrame(
        {"source": only_unsigned, "interpretation": "absent_from_signed_network; no direction inferred"}
    ),
    O / "unsigned_only_25_sources.tsv",
)
save(edges, O / "unsigned_target_definition.tsv.gz")
objects = {}
prov = [dict(path=str(q), sha256=sha(q), bytes=q.stat().st_size) for q in [rawpath, signpath, base]]
for st in STUDIES:
    src = R / "expression" / SC / st
    xp = src / "unique_symbol_logCPM.tsv.gz"
    sp = src / "samples_NO_FORCE.tsv"
    x = pd.read_csv(xp, sep="\t", index_col=0)
    s = pd.read_csv(sp, sep="\t", dtype=str)
    assert x.index.is_unique and s.sample_id.is_unique and set(s.sample_id) == set(x.columns)
    x = x.loc[:, s.sample_id]
    assert np.isfinite(x.to_numpy()).all()
    objects[st] = (x, s)
    prov.extend([dict(path=str(q), sha256=sha(q), bytes=q.stat().st_size) for q in [xp, sp]])
common = sorted(set.intersection(*(set(x.index) for x, s in objects.values())))
save(pd.DataFrame({"symbol": common}), O / "common_background.tsv")
save(pd.DataFrame(prov), O / "input_SHA256.tsv")


def score(x):
    symbols = list(x.index)
    gi = {g: i for i, g in enumerate(symbols)}
    G = len(x)
    E = x.to_numpy(float)
    rank = stats.rankdata(E, axis=0) / G
    rows = []
    rr = []
    cc = []
    vv = []
    for j, source in enumerate(sources):
        genes = groups.get(source, [])
        measured = [g for g in genes if g in gi]
        ids = [gi[g] for g in measured]
        rows.append(
            dict(
                feature_id="UnsignedRegulon:" + source,
                name=source,
                layer="UnsignedRegulon",
                definition_genes=len(genes),
                measured_genes=len(ids),
                coverage=len(ids) / len(genes) if genes else np.nan,
                definition_status="RAW_UNDIRECTED_TARGETS" if genes else "NO_RAW_TARGET_DEFINITION",
                coverage_status="MEASURED" if ids else "NO_MEASURED_MEMBERS",
                sparse_1to4=0 < len(ids) < 5,
                unsigned_only_source=source in only_unsigned,
                measured_targets=";".join(measured),
            )
        )
        if ids:
            rr.extend([j] * len(ids))
            cc.extend(ids)
            vv.extend([1 / len(ids)] * len(ids))
    A = sparse.csr_matrix((vv, (rr, cc)), shape=(len(sources), G))
    primary = A @ rank
    mean = A @ E
    zero = np.array([r["measured_genes"] == 0 for r in rows])
    primary[zero] = np.nan
    mean[zero] = np.nan
    return pd.DataFrame(rows), {"primary": primary, "alternate_score": mean}


scoredata = {}
meta = []
for st, (x, s) in objects.items():
    fm, arr = score(x)
    cm, ca = score(x.loc[common])
    assert fm.feature_id.tolist() == cm.feature_id.tolist()
    arr["common_background"] = ca["primary"]
    fm["common_measured_genes"] = cm.measured_genes
    fm["study_id"] = st
    scoredata[st] = (fm, arr, s)
    meta.append(fm)
    save(fm, O / f"{st}_feature_universe.tsv")
    save(s, O / f"{st}_samples_NO_FORCE.tsv")
    np.savez_compressed(
        O / f"{st}_scores.npz", **arr, samples=s.sample_id.to_numpy(str), features=fm.feature_id.to_numpy(str)
    )
save(pd.concat(meta), O / "complete_feature_universe.tsv")
definition = {
    "utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
    "clinical_read": False,
    "expression_scenario": SC,
    "sources": 1201,
    "only_unsigned_sources": 25,
    "selection": "all source union from existing signed and raw ledgers, targets from deduplicated raw source-target pairs; no training/candidate gate",
    "interpretation": "unsigned target-expression response, NOT TF activity",
    "primary": "within-sample full-background percentile rank mean over observed raw targets; no direction weights",
    "alternate": "mean target logCPM",
    "common_background": "mean target percentile ranks within intersection of all four cohort symbol backgrounds",
    "sparse_1to4": "reported annotation only, not excluded",
    "minimum_target_requirement": "at least one measured value to compute mean; empty sets retained with reason",
    "BH": "one full 1201-source UnsignedRegulon family per endpoint/scenario; five-endpoint union also reported; original signed family not recomputed",
    "fit_code_SHA256": sha(base),
    "wild_seed_base": 20261106,
    "wild_count": "all 2^n signs for n<=11, otherwise9999; all p=(extreme+1)/(B+1)",
    "not_executed": "signed_rank sensitivity is inapplicable to unsigned definitions; primary itself already rank based",
}
(O / "RNA_domain_before_clinical.json").write_text(json.dumps(definition, ensure_ascii=False, indent=2))
cp = R / "clinical/model_design.tsv"
CL = rd(cp).fillna({"post_sample_id": "", "arm": ""})
assert CL.groupby("endpoint_id").size().to_dict() == dict(zip(ENDPOINTS, [18, 11, 8, 51, 51]))
save(CL, O / "clinical_bridge_reused.tsv")


def canon(v):
    s = str(v)
    return s[:-2] if s.endswith(".0") else s


for z in CL.itertuples():
    s = objects[z.study_id][1].set_index("sample_id")
    for sample, tp in [(z.pre_sample_id, "pre" if z.longitudinal else "baseline")] + (
        [(z.post_sample_id, "post")] if z.longitudinal else []
    ):
        assert (
            sample in s.index
            and canon(s.loc[sample, "donor_id"]) == canon(z.donor_id)
            and s.loc[sample, "timepoint"] == tp
        )
primary = []
allsens = []
for ei, ep in enumerate(ENDPOINTS):
    od = O / ep
    od.mkdir(exist_ok=True)
    cl = CL[CL.endpoint_id == ep].copy()
    st = cl.study_id.iloc[0]
    fm, arr, s = scoredata[st]
    index = {v: i for i, v in enumerate(s.sample_id)}
    pre = np.array([index[v] for v in cl.pre_sample_id])
    long = ep in ENDPOINTS[:3]
    post = np.array([index[v] for v in cl.post_sample_id]) if long else None
    n = len(cl)
    Z = np.ones((n, 1))
    y = cl.force_outcome.to_numpy(float)
    if ep != "GSE208639_1RM":
        y = np.log(y)
    if ep in ENDPOINTS[:2]:
        Z = np.column_stack([Z, np.log(cl.force_baseline.to_numpy(float))])
    if ep == ENDPOINTS[0]:
        Z = np.column_stack([Z, cl.arm.eq("CET").astype(float), cl.arm.eq("RES").astype(float)])
    if not long:
        Z = np.column_stack([Z, cl.age.to_numpy(float)])
    assert np.linalg.matrix_rank(Z) == Z.shape[1]
    save(cl, od / "model_sample_identity.tsv")
    np.savez_compressed(od / "outcome_design.npz", y=y, Z=Z)
    records = []
    for variant in [
        "primary",
        "baseline_RNA_adjusted",
        "logratio",
        "partial_spearman",
        "alternate_score",
        "common_background",
    ]:
        if variant == "baseline_RNA_adjusted" and not long:
            continue
        if variant == "logratio" and ep not in ENDPOINTS[:2]:
            continue
        E = arr[variant if variant in arr else "primary"]
        rawx = E[:, post] - E[:, pre] if long else E[:, pre]
        X = standard(rawx)
        yy = y.copy()
        zz = Z.copy()
        extra = None
        if variant == "baseline_RNA_adjusted":
            extra = standard(E[:, pre])
        if variant == "logratio":
            yy = y - np.log(cl.force_baseline.to_numpy(float))
            zz = np.delete(Z, 1, axis=1)
        if variant == "partial_spearman":
            X = standard(stats.rankdata(rawx, axis=1, nan_policy="omit"))
            yy = stats.rankdata(y)
            for k in range(1, zz.shape[1]):
                if len(np.unique(zz[:, k])) > 2:
                    zz[:, k] = stats.rankdata(zz[:, k])
        est, dg, df = fit(X, yy, zz, extra)
        q = fm.copy()
        q["endpoint_id"] = ep
        q["variant"] = variant
        q["n"] = n
        q["df"] = df
        for j, col in enumerate(
            [
                "beta",
                "SE_HC3",
                "t_HC3",
                "PValue",
                "CI_low",
                "CI_high",
                "max_hat",
                "max_cook",
                "LOO_beta_min",
                "LOO_beta_max",
            ]
        ):
            q[col] = est[:, j]
        q["LOO_same_sign_fraction"] = np.mean(np.sign(dg["LOO_beta"]) == np.sign(est[:, 0, None]), axis=1)
        q.loc[~np.isfinite(q.beta), "LOO_same_sign_fraction"] = np.nan
        q["status"] = np.where(
            np.isfinite(q.PValue),
            "ESTIMATED",
            np.where(q.measured_genes == 0, "NO_MEASURED_TARGETS", "NONESTIMABLE_CONSTANT_OR_NUMERICAL_RANK"),
        )
        if variant == "common_background":
            q.loc[q.common_measured_genes == 0, "status"] = "NO_COMMON_BACKGROUND_TARGETS"
        q["BH_endpoint_layer"] = bh_planned(q.PValue)
        q["BH_endpoint_estimable_only"] = bh(q.PValue)
        q["effect_unit"] = (
            "rank-outcome units per SD ranked predictor"
            if variant == "partial_spearman"
            else (
                "1RM percentage points per SD"
                if ep == "GSE208639_1RM"
                else "relative strength percent per SD"
            )
        )
        for src, dest in [("beta", "effect"), ("CI_low", "effect_CI_low"), ("CI_high", "effect_CI_high")]:
            q[dest] = (
                q[src] if ep == "GSE208639_1RM" or variant == "partial_spearman" else 100 * np.expm1(q[src])
            )
        if variant == "primary":
            q["wild_P"], nb, wm, extreme, valid = wild(X, y, Z, q.t_HC3.to_numpy(), 20261106 + ei)
            q["wild_BH_endpoint_layer"] = bh_planned(q.wild_P)
            q["wild_BH_estimable_only"] = bh(q.wild_P)
            q["wild_draws"] = nb
            q["wild_method"] = wm
            q["wild_extreme_count"] = extreme
            q["wild_valid_draws"] = valid
            q["wild_resolution"] = 1 / (nb + 1)
            primary.append(q)
        arrays = dict(
            x_raw=rawx,
            x_standardized=X,
            baseline_RNA=E[:, pre],
            **dg,
            features=fm.feature_id.to_numpy(str),
            donors=cl.donor_id.to_numpy(str),
            y=yy,
            Z=zz,
        )
        if extra is not None:
            arrays["baseline_RNA_standardized"] = extra
        np.savez_compressed(od / (variant + "_model_arrays.npz"), **arrays)
        save(q, od / (variant + ".tsv.gz"))
        records.append(q)
    allr = pd.concat(records, ignore_index=True)
    allsens.append(allr)
    save(allr, od / "all_models.tsv.gz")
    save(
        allr.groupby("variant")
        .agg(
            tests=("feature_id", "size"),
            estimable=("PValue", "count"),
            BH05=("BH_endpoint_layer", lambda x: (x < 0.05).sum()),
            minimum_BH=("BH_endpoint_layer", "min"),
        )
        .reset_index(),
        od / "summary.tsv",
    )
    (od / "COMPLETE.json").write_text(
        json.dumps(
            {
                "endpoint": ep,
                "n": n,
                "models": len(allr),
                "features": 1201,
                "utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
            },
            indent=2,
        )
    )
    print("ENDPOINT_DONE", SC, ep, int((records[0].BH_endpoint_layer < 0.05).sum()), flush=True)
P = pd.concat(primary, ignore_index=True)
P["BH_all_endpoints_layer"] = bh_planned(P.PValue)
P["BH_all_endpoints_estimable_only"] = bh(P.PValue)
P["wild_BH_all_endpoints_layer"] = bh_planned(P.wild_P)
save(P, O / "all_primary.tsv.gz")
A = pd.concat(allsens, ignore_index=True)
A["BH_all_endpoints_layer"] = A.groupby("variant").PValue.transform(lambda x: bh_planned(x))
save(A, O / "all_sensitivity_models.tsv.gz")
summ = (
    P.groupby("endpoint_id")
    .agg(
        tests=("feature_id", "size"),
        estimable=("PValue", "count"),
        raw_P05=("PValue", lambda x: (x < 0.05).sum()),
        BH05=("BH_endpoint_layer", lambda x: (x < 0.05).sum()),
        wild_BH05=("wild_BH_endpoint_layer", lambda x: (x < 0.05).sum()),
        min_BH=("BH_endpoint_layer", "min"),
    )
    .reset_index()
)
save(summ, O / "summary.tsv")
complete = {
    "utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
    "main_tests": len(P),
    "sensitivities_rows": len(A),
    "clinical_bridge_sha256": sha(cp),
    "sources": 1201,
    "seed": 20261106,
    "versions": {"python": platform.python_version(), "numpy": np.__version__, "pandas": pd.__version__},
    "main_model": "HC3+t with shared fit implementation; complete per-variant LOO arrays saved",
    "wild": "restricted-null HC2 residual/HC3 studentized, +1 all cases; not exact randomization",
    "code_sha256": sha(__file__),
    "fit_implementation_sha256": sha(base),
    "interpretation": "unsigned target response, NOT TF activity",
}
(O / "COMPLETE.json").write_text(json.dumps(complete, indent=2))
print("UNSIGNED_COMPLETE", SC, complete, flush=True)
