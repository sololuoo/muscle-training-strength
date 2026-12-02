#!/usr/bin/env python
"""Open RNA-strength analysis; complete assay domains, no DE/candidate gate.
Full-domain restricted-null wild bootstrap is a small-sample sensitivity, not
an exact randomization test. No outcomes choose genes, scores, or parameters.
"""

from pathlib import Path
import argparse, json, hashlib, datetime, platform
from rna_model_math import fit, standard
import numpy as np, pandas as pd
from scipy import stats, sparse

p = argparse.ArgumentParser()
p.add_argument("root")
p.add_argument("--expression-scenario", default="existing_QC")
a = p.parse_args()
R = Path(a.root)
B = R.parent
SC = a.expression_scenario
O = R / "results/rna/strength" / (SC + "_reviewed")
O.mkdir(parents=True, exist_ok=True)


def rd(p):
    return pd.read_csv(p, sep="\t")


def save(d, p):
    p.parent.mkdir(parents=True, exist_ok=True)
    d.to_csv(p, sep="\t", index=False, na_rep="NA")


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def bh(x):
    x = np.asarray(x, float)
    out = np.full(len(x), np.nan)
    good = np.isfinite(x)
    if good.any():
        out[good] = stats.false_discovery_control(x[good], method="bh")
    return out


def bh_planned(x):
    x = np.asarray(x, float)
    return stats.false_discovery_control(np.where(np.isfinite(x), x, 1), method="bh")


STUDIES = ["GSE137832", "GSE184951", "GSE208639", "GSE167186"]
ENDPOINTS = ["GSE137832_1RM", "GSE184951_knee", "GSE208639_1RM", "GSE167186_legpress", "GSE167186_grip"]
libs = {
    "Hallmark": "h.all.v2025.1.Hs.symbols.gmt",
    "Reactome": "c2.cp.reactome.v2025.1.Hs.symbols.gmt",
    "GO_BP": "c5.go.bp.v2025.1.Hs.symbols.gmt",
}
sets = []
for lib, name in libs.items():
    for line in (R / "resources" / name).read_text().splitlines():
        x = line.split("\t")
        sets.append((lib, x[0], sorted(set(x[2:]))))
net = rd(R / "resources/collectri_signed.tsv")
assert not net.duplicated(["source", "target"]).any()
regs = sorted(net.source.unique())
groups = {k: z for k, z in net.groupby("source")}
objects = {}
prov = []
meta = []
for st in STUDIES:
    src = R / "expression" / SC / st
    xp = src / ("all_feature_logCPM.tsv.gz" if SC == "feature_union" else "unique_symbol_logCPM.tsv.gz")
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


def score(x, background=None):
    if background is not None:
        x = x.loc[background]
    symbols = list(x.index)
    gi = {g: i for i, g in enumerate(symbols)}
    G = len(x)
    E = x.to_numpy(float)
    rank = (stats.rankdata(E, axis=0) - 0.5) / G
    if SC == "feature_union":
        fm = pd.DataFrame(
            [
                dict(
                    feature_id="Feature:" + str(g),
                    name=str(g),
                    layer="Feature",
                    definition_genes=1,
                    measured_genes=1,
                    status="ESTIMABLE",
                    sparse_coverage=False,
                )
                for g in symbols
            ]
        )
        return fm, {"primary": E, "alternate_score": E.copy(), "signed_rank": E.copy()}
    rows = []
    rr = []
    cc = []
    vv = []
    for j, (lib, name, genes) in enumerate(sets):
        ids = [gi[g] for g in genes if g in gi]
        rows.append(
            dict(
                feature_id=lib + ":" + name,
                name=name,
                layer=lib,
                definition_genes=len(genes),
                measured_genes=len(ids),
                status="ESTIMABLE"
                if len(ids) >= 2
                else "SINGLE_MEMBER_GENE_ONLY"
                if ids
                else "NO_MEASURED_MEMBERS",
                sparse_coverage=len(ids) < 5,
            )
        )
        if ids:
            rr.extend([j] * len(ids))
            cc.extend(ids)
            vv.extend([1 / len(ids)] * len(ids))
    A = sparse.csr_matrix((vv, (rr, cc)), shape=(len(sets), G))
    pathrank = A @ rank
    pathmean = A @ E
    zeros = np.array([r["measured_genes"] < 2 for r in rows])
    pathrank[zeros] = np.nan
    pathmean[zeros] = np.nan
    W = np.zeros((G, len(regs)))
    for j, reg in enumerate(regs):
        z = groups[reg]
        ids = [(gi[e.target], e.weight) for e in z.itertuples() if e.target in gi]
        for k, w in ids:
            W[k, j] = w
        rows.append(
            dict(
                feature_id="Regulon:" + reg,
                name=reg,
                layer="Regulon",
                definition_genes=len(z),
                measured_genes=len(ids),
                status="ESTIMABLE" if ids else "NO_MEASURED_MEMBERS",
                sparse_coverage=len(ids) < 5,
            )
        )

    def ulm(E):
        wc = W - W.mean(0)
        ec = E - E.mean(0)
        den = np.sqrt((wc * wc).sum(0)[:, None] * (ec * ec).sum(0)[None, :])
        rho = np.divide(wc.T @ ec, den, out=np.full((W.shape[1], E.shape[1]), np.nan), where=den > 0)
        rho = np.clip(rho, -1 + 1e-12, 1 - 1e-12)
        return rho * np.sqrt((G - 2) / (1 - rho * rho))

    n = (W != 0).sum(0)
    regRank = np.divide(
        W.T @ rank, n[:, None], out=np.full((len(regs), E.shape[1]), np.nan), where=n[:, None] > 0
    )
    main = np.vstack([E, pathrank, ulm(E)])
    center = np.vstack([E, pathmean, ulm(E - E.mean(1, keepdims=True))])
    rankscore = np.vstack([E, pathrank, regRank])
    gm = [
        dict(
            feature_id="Gene:" + g,
            name=g,
            layer="Gene",
            definition_genes=1,
            measured_genes=1,
            status="ESTIMABLE",
            sparse_coverage=False,
        )
        for g in symbols
    ]
    return pd.DataFrame(gm + rows), {"primary": main, "alternate_score": center, "signed_rank": rankscore}


scoredata = {}
for st, (x, s) in objects.items():
    print("SCORE", st, x.shape, flush=True)
    fm, arr = score(x)
    if SC == "feature_union":
        cross = arr["primary"].copy()
    else:
        cm, ca = score(x, common)
        commonmap = dict(zip(cm.feature_id, range(len(cm))))
        cross = np.full_like(arr["primary"], np.nan)
        for j, fid in enumerate(fm.feature_id):
            if fid in commonmap:
                cross[j] = ca["primary"][commonmap[fid]]
    arr["common_background"] = cross
    if SC == "design_filter":
        fp = R / "expression" / SC / st / "all_feature_logCPM.tsv.gz"
        fx = pd.read_csv(fp, sep="\t", index_col=0).loc[:, s.sample_id]
        assert fx.index.is_unique
        ff = pd.DataFrame(
            [
                dict(
                    feature_id="Feature:" + str(g),
                    name=str(g),
                    layer="Feature",
                    definition_genes=1,
                    measured_genes=1,
                    status="ESTIMABLE",
                    sparse_coverage=False,
                )
                for g in fx.index
            ]
        )
        fm = pd.concat([fm, ff], ignore_index=True)
        for sc in arr:
            arr[sc] = np.vstack([arr[sc], fx.to_numpy(float)])
    scoredata[st] = (fm, arr, s)
    fm["study_id"] = st
    meta.append(fm)
    save(fm, O / f"{st}_feature_universe.tsv")
    save(s, O / f"{st}_samples_NO_FORCE.tsv")
    np.savez_compressed(
        O / f"{st}_scores.npz", **arr, samples=s.sample_id.to_numpy(str), features=fm.feature_id.to_numpy(str)
    )
save(pd.concat(meta), O / "complete_feature_universe.tsv")
(O / "RNA_domain_before_clinical.json").write_text(
    json.dumps(
        {
            "utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
            "clinical_read": False,
            "selection": "all measured symbols and all fixed GMT/CollecTRI resource definitions, no training DE or old candidate filter",
            "seed": 20261106,
            "expression_scenario": SC,
            "minimum_targets": 1,
            "minimum_pathway_members_for_strength": 2,
            "single_member_handling": "kept coverage ledger and gene-layer evidence, not called pathway inference",
            "sparse_members_flag_below": 5,
            "BH": "complete declared layer family, NA occupies p=1 for correction only; estimable-only additionally shown",
        },
        indent=2,
    )
)
# Reuse previously delivered legal bridge, no QMT or new identities.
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


def wild(X, y, Z, observed_t, seed):
    n = len(y)
    iz = np.linalg.inv(Z.T @ Z)
    M = np.eye(n) - Z @ iz @ Z.T
    h0 = 1 - np.diag(M)
    e0 = M @ y
    rx = X @ M
    ss = (rx * rx).sum(1)
    F = len(X)
    exact = n <= 11
    if exact:
        W = (((np.arange(2**n)[:, None] >> np.arange(n)) & 1) * 2 - 1).T.astype(float)
    else:
        W = np.random.default_rng(seed).choice([-1.0, 1.0], size=(n, 9999))
    Y = M @ (e0[:, None] / np.sqrt(1 - h0)[:, None] * W)
    Y2 = Y * Y
    nb = Y.shape[1]
    pv = np.full(F, np.nan)
    for start in range(0, F, 128):
        sl = slice(start, start + 128)
        x = rx[sl]
        s = ss[sl]
        h = h0[None, :] + x * x / s[:, None]
        a = x * x / (1 - h) ** 2
        num = x @ Y
        b = num / s[:, None]
        den = a @ Y2 - 2 * b * ((a * x) @ Y) + b * b * np.sum(a * x * x, axis=1)[:, None]
        tb = np.divide(num, np.sqrt(np.maximum(den, 0)), out=np.full_like(num, np.nan), where=den > 0)
        count = (abs(tb) >= abs(observed_t[sl, None]) - 1e-12).sum(1)
        good = np.isfinite(observed_t[sl]) & (s > 1e-12) & np.isfinite(tb).all(1)
        pv[sl] = np.where(good, (count + 1) / (nb + 1), np.nan)
    return pv, nb, "exhaustive_Rademacher_weights_plusone" if exact else "seeded_Rademacher_9999"


primary = []
summ = []
for ei, ep in enumerate(ENDPOINTS):
    od = O / ep
    od.mkdir(exist_ok=True)
    if (od / "COMPLETE.json").exists():
        primary.append(rd(od / "primary.tsv.gz"))
        print("RESUME_SKIP", ep, flush=True)
        continue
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
        "signed_rank",
        "common_background",
    ]:
        if SC == "feature_union" and variant in ["alternate_score", "signed_rank", "common_background"]:
            continue
        if variant == "baseline_RNA_adjusted" and not long:
            continue
        if variant == "logratio" and ep not in ENDPOINTS[:2]:
            continue
        scorevariant = variant if variant in arr else "primary"
        E = arr[scorevariant]
        raw = E[:, post] - E[:, pre] if long else E[:, pre]
        X = standard(raw)
        yy = y.copy()
        zz = Z.copy()
        extra = None
        if variant == "baseline_RNA_adjusted":
            extra = standard(E[:, pre])
        if variant == "logratio":
            yy = y - np.log(cl.force_baseline.to_numpy(float))
            zz = np.delete(Z, 1, axis=1)
        if variant == "partial_spearman":
            X = standard(stats.rankdata(raw, axis=1, nan_policy="omit"))
            yy = stats.rankdata(y)
            zz = Z.copy()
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
        q["LOO_same_sign_fraction"] = np.nanmean(np.sign(dg["LOO_beta"]) == np.sign(est[:, 0, None]), axis=1)
        q.loc[~np.isfinite(q.beta), "LOO_same_sign_fraction"] = np.nan
        q["status"] = np.where(
            np.isfinite(q.PValue), "ESTIMATED", "NONESTIMABLE_OR_NO_COVERAGE_OR_NUMERICAL_RANK"
        )
        q["BH_endpoint_layer"] = q.groupby("layer").PValue.transform(lambda z: bh_planned(z.to_numpy()))
        q["BH_endpoint_estimable_only"] = q.groupby("layer").PValue.transform(lambda z: bh(z.to_numpy()))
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
            print("WILD_START", ep, len(q), flush=True)
            q["wild_P"], nb, wm = wild(X, y, Z, q.t_HC3.to_numpy(), 20261106 + ei)
            q["wild_BH_endpoint_layer"] = q.groupby("layer").wild_P.transform(
                lambda z: bh_planned(z.to_numpy())
            )
            q["wild_BH_estimable_only"] = q.groupby("layer").wild_P.transform(lambda z: bh(z.to_numpy()))
            q["wild_draws"] = nb
            q["wild_method"] = wm
            np.savez_compressed(
                od / "primary_model_arrays.npz",
                x_raw=raw,
                x_standardized=X,
                baseline_RNA=E[:, pre],
                **dg,
                features=fm.feature_id.to_numpy(str),
                donors=cl.donor_id.to_numpy(str),
            )
            save(q, od / "primary.tsv.gz")
            primary.append(q)
            print("MAIN_DONE", ep, int((q.BH_endpoint_layer < 0.05).sum()), flush=True)
        save(q, od / (variant + ".tsv.gz"))
        records.append(q)
    allr = pd.concat(records, ignore_index=True)
    save(allr, od / "all_models.tsv.gz")
    save(
        allr.groupby(["variant", "layer"])
        .agg(
            tests=("feature_id", "size"),
            estimable=("PValue", "count"),
            raw_P05=("PValue", lambda v: (v < 0.05).sum()),
            BH05=("BH_endpoint_layer", lambda v: (v < 0.05).sum()),
            min_BH=("BH_endpoint_layer", "min"),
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
                "features": len(fm),
                "independent_unit": "donor",
                "utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
            },
            indent=2,
        )
    )
P = pd.concat(primary, ignore_index=True)
P["BH_all_endpoints_layer"] = P.groupby("layer").PValue.transform(lambda z: bh_planned(z.to_numpy()))
P["BH_all_endpoints_estimable_only"] = P.groupby("layer").PValue.transform(lambda z: bh(z.to_numpy()))
P["wild_BH_all_endpoints_layer"] = P.groupby("layer").wild_P.transform(lambda z: bh_planned(z.to_numpy()))
save(P, O / "all_primary.tsv.gz")
save(
    P.groupby(["endpoint_id", "layer"])
    .agg(
        tests=("feature_id", "size"),
        estimable=("PValue", "count"),
        raw_P05=("PValue", lambda v: (v < 0.05).sum()),
        BH05=("BH_endpoint_layer", lambda v: (v < 0.05).sum()),
        wild_BH05=("wild_BH_endpoint_layer", lambda v: (v < 0.05).sum()),
        minimum_BH=("BH_endpoint_layer", "min"),
    )
    .reset_index(),
    O / "summary.tsv",
)
(O / "COMPLETE.json").write_text(
    json.dumps(
        {
            "utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
            "main_tests": len(P),
            "clinical_bridge_sha256": sha(cp),
            "seed": 20261106,
            "versions": {
                "python": platform.python_version(),
                "numpy": np.__version__,
                "pandas": pd.__version__,
            },
            "main_model": "HC3 t residual df",
            "wild": "restricted-null HC2 residual Rademacher studentized HC3; exhaustive weights n<=11, 9999 otherwise; not exact randomization",
            "code_sha256": sha(__file__),
        },
        indent=2,
    )
)
print("STRENGTH_COMPLETE", len(P), flush=True)
