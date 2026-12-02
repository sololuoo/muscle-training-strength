"""Open regulatory and all-direction co-response analysis. No strength data read."""

import pathlib, sys, json, itertools, hashlib, datetime, platform
import numpy as np, pandas as pd
from scipy import stats
from npz_storage import save

np.savez_compressed = save
scenario = sys.argv[2] if len(sys.argv) > 2 else "union"
R = pathlib.Path(sys.argv[1])
O = R / f"results/regulatory/{scenario}"
OLD = R
O.mkdir(parents=True, exist_ok=True)
TYPES = ["Endothelial", "FAP", "Immune", "Pericyte", "Satellite", "Type_I", "Type_IIA"]
VARIANTS = ["LR_raw", "LR_disease_partial", "LR_receptor_removed_TF", "ligand_only", "ligand_disease_partial"]
NET = pd.read_csv(OLD / "resources/collectri_signed.tsv", sep="\t")
RAW = pd.read_csv(OLD / "resources/collectri_edge_ledger.tsv", sep="\t")
LR = pd.read_csv(OLD / "resources/liana_consensus.tsv", sep="\t").drop_duplicates().reset_index(drop=True)
LR["lr_id"] = np.arange(len(LR))
SOURCES = sorted(set(NET.source) | set(RAW.source.dropna()))
NS = len(SOURCES)
SI = {s: i for i, s in enumerate(SOURCES)}
RES = R / f"resources/regulatory/{scenario}"
RES.mkdir(exist_ok=True)
LR.to_csv(RES / "LR_index.tsv", sep="\t", index=False)
pd.DataFrame({"tf_id": np.arange(NS), "source": SOURCES}).to_csv(RES / "TF_index.tsv", sep="\t", index=False)
for f in [
    "collectri_signed.tsv",
    "collectri_edge_ledger.tsv",
    "collectri_manifest.json",
    "liana_manifest.json",
]:
    (RES / f).write_bytes((OLD / "resources" / f).read_bytes())


def bh(p):
    a = np.asarray(p, float)
    q = np.full(a.shape, np.nan)
    ok = np.isfinite(a)
    v = a[ok]
    if len(v):
        q[ok] = stats.false_discovery_control(v, method="bh")
    return q


def paired(d):
    n = d.shape[-1]
    mean = d.mean(-1)
    se = d.std(-1, ddof=1) / np.sqrt(n)
    p = np.full(mean.shape, np.nan)
    ok = np.isfinite(mean) & (se > 0)
    p[ok] = 2 * stats.t.sf(abs(mean[ok] / se[ok]), n - 1)
    p[(mean == 0) & (se == 0)] = 1
    c = stats.t.ppf(0.975, n - 1) * se
    return mean, se, p, mean - c, mean + c


def score_moments(G, sw, sw2, sx, sx2, wtx):
    cov = wtx - sw[:, None] * sx[None, :] / G
    den = (
        np.sqrt(np.maximum(sw2 - sw * sw / G, 0))[:, None]
        * np.sqrt(np.maximum(sx2 - sx * sx / G, 0))[None, :]
    )
    rho = np.divide(cov, den, out=np.full(cov.shape, np.nan), where=den > 0)
    rho = np.clip(rho, -1 + 1e-12, 1 - 1e-12)
    return rho * np.sqrt((G - 2) / (1 - rho * rho))


def corr(A, B, Z=None):
    # Rows are hypotheses; columns independent donors. No rank cutoff beyond estimability.
    A = A - A.mean(1)[:, None]
    B = B - B.mean(1)[:, None]
    k = 1
    if Z is not None:
        k = np.linalg.matrix_rank(Z)
        A = A - (Z @ np.linalg.lstsq(Z, A.T, rcond=None)[0]).T
        B = B - (Z @ np.linalg.lstsq(Z, B.T, rcond=None)[0]).T
    den = np.sqrt((A * A).sum(1))[:, None] * np.sqrt((B * B).sum(1))[None, :]
    rr = np.divide(A @ B.T, den, out=np.full((len(A), len(B)), np.nan), where=den > 0)
    rr = np.clip(rr, -1 + 1e-12, 1 - 1e-12)
    df = A.shape[1] - k - 1
    pp = 2 * stats.t.sf(abs(rr * np.sqrt(df / (1 - rr * rr))), df) if df > 0 else np.full(rr.shape, np.nan)
    return rr, pp


data = {}
tf_tables = []
coverage = []
audit = []
for ct in TYPES:
    ex = O / "expression"
    x = pd.read_csv(ex / f"{ct}_expression.tsv.gz", sep="\t", index_col=0)
    m = pd.read_csv(ex / f"{ct}_samples.tsv", sep="\t")
    x = x.loc[:, m.pseudobulk_id]
    assert x.index.is_unique and np.isfinite(x.to_numpy()).all()
    genes = x.index
    gi = {g: i for i, g in enumerate(genes)}
    X = x.to_numpy()
    W = np.zeros((len(x), NS))
    for e in NET.itertuples():
        if e.target in gi:
            W[gi[e.target], SI[e.source]] = e.weight
    sw = W.sum(0)
    sw2 = (W * W).sum(0)
    sx = X.sum(0)
    sx2 = (X * X).sum(0)
    wtx = W.T @ X
    act = score_moments(len(X), sw, sw2, sx, sx2, wtx)
    nt = (W != 0).sum(0)
    u = RAW[["source", "target"]].dropna().drop_duplicates()
    rank = x.rank(axis=0, pct=True).to_numpy()
    unsigned = np.full_like(act, np.nan)
    nu = np.zeros(NS, int)
    for source, e in u.groupby("source"):
        inds = [gi[t] for t in e.target if t in gi]
        nu[SI[source]] = len(inds)
        if inds:
            unsigned[SI[source]] = rank[inds].mean(0)
    donors = sorted(m.donor_id.unique())
    idx = m.reset_index().set_index(["donor_id", "trained_status"])["index"]
    pre = np.array([idx.loc[(d, "Untrained")] for d in donors])
    post = np.array([idx.loc[(d, "Trained")] for d in donors])
    assert len(pre) * 2 == len(m)
    disease = m.drop_duplicates("donor_id").set_index("donor_id").loc[donors, "disease_group"].to_numpy()
    delta = act[:, post] - act[:, pre]
    for method, aa, nc in [("signed_ULM", act, nt), ("unsigned_target_rank", unsigned, nu)]:
        dd = aa[:, post] - aa[:, pre]
        mu, se, p, lo, hi = paired(dd)
        z = pd.DataFrame(
            {
                "cell_type": ct,
                "source": SOURCES,
                "method": method,
                "n_pairs": len(donors),
                "targets_measured": nc,
                "sparse_1to4": (nc > 0) & (nc < 5),
                "effect": mu,
                "SE": se,
                "CI_low": lo,
                "CI_high": hi,
                "PValue": p,
                "BH_celltype": bh(p),
                "status": np.where(
                    np.isfinite(p),
                    "estimated",
                    np.where(nc == 0, "no_measured_targets", "constant_or_nonfinite"),
                ),
            }
        )
        tf_tables.append(z)
        pd.DataFrame(aa, index=SOURCES, columns=m.pseudobulk_id).to_csv(
            ex / f"{ct}_{method}_scores.tsv.gz", sep="\t"
        )
    cv = pd.DataFrame(
        {
            "cell_type": ct,
            "source": SOURCES,
            "signed_targets_measured": nt,
            "unsigned_targets_measured": nu,
            "removed_old_five_target_rule": (nt > 0) & (nt < 5),
        }
    )
    coverage.append(cv)
    # Independent scipy direct slope-t sample checks (not the moment implementation).
    for j in np.flatnonzero(nt > 0)[:: max(1, np.count_nonzero(nt) // 20)]:
        for col in [0, len(m) - 1]:
            z = stats.linregress(W[:, j], X[:, col])
            expected = z.slope / z.stderr
            err = abs(expected - act[j, col])
            audit.append({"cell_type": ct, "source": SOURCES[j], "sample_col": col, "error": err})
            assert err < 1e-7
    data[ct] = dict(
        x=x,
        m=m,
        X=X,
        W=W,
        gi=gi,
        act=act,
        delta=delta,
        pre=pre,
        post=post,
        donors=donors,
        disease=disease,
        nt=nt,
        mom=(len(X), sw, sw2, sx, sx2, wtx),
    )
    print("TF_COMPLETE", ct, len(x), int((nt > 0).sum()), int(((nt > 0) & (nt < 5)).sum()), flush=True)
TF = pd.concat(tf_tables, ignore_index=True)
for method, ix in TF.groupby("method").groups.items():
    TF.loc[ix, "BH_all_celltypes"] = bh(TF.loc[ix, "PValue"])
TF.to_csv(O / "all_TF_training_results.tsv.gz", sep="\t", index=False)
pd.concat(coverage).to_csv(O / "all_TF_coverage.tsv", sep="\t", index=False)
pd.DataFrame(audit).to_csv(
    R / f"reviews/regulatory/{scenario}/TF_direct_numerical_audit.tsv", sep="\t", index=False
)


def complexes(d, column, pre, post):
    x = d["x"]
    arr = np.full((len(LR), len(pre) * 2), np.nan)
    miss = []
    ids = np.column_stack([pre, post]).ravel()
    for i, label in enumerate(LR[column]):
        genes = label.split("_")
        missing = sorted(set(genes) - set(x.index))
        miss.append(";".join(missing))
        if not missing:
            arr[i] = x.iloc[:, ids].loc[genes].min(0).to_numpy()
    return arr, miss


pairs = []
lrtable = []
corrsummary = []
auditcorr = []
for sender, receiver in itertools.product(TYPES, repeat=2):
    tag = sender + "__" + receiver
    D = O / "correlations" / tag
    D.mkdir(parents=True, exist_ok=True)
    s = data[sender]
    r = data[receiver]
    donors = sorted(set(s["donors"]) & set(r["donors"]))
    sp = [s["donors"].index(d) for d in donors]
    rp = [r["donors"].index(d) for d in donors]
    n = len(donors)
    l, lmiss = complexes(s, "ligand", s["pre"][sp], s["post"][sp])
    rec, rmiss = complexes(r, "receptor", r["pre"][rp], r["post"][rp])
    ld = l[:, 1::2] - l[:, ::2]
    rd = rec[:, 1::2] - rec[:, ::2]
    lr = (ld + rd) / 2
    td = r["delta"][:, rp]
    g = (r["disease"][rp] == "T2D").astype(float)
    Z = np.column_stack([np.ones(n), g])
    zrank = np.linalg.matrix_rank(Z)
    mu, se, p, lo, hi = paired(lr)
    z = LR.copy()
    z["sender"] = sender
    z["receiver"] = receiver
    z["n_pairs"] = n
    z["effect"] = mu
    z["SE"] = se
    z["CI_low"] = lo
    z["CI_high"] = hi
    z["PValue"] = p
    z["ligand_effect"] = ld.mean(1)
    z["receptor_effect"] = rd.mean(1)
    z["missing_ligand_components"] = lmiss
    z["missing_receptor_components"] = rmiss
    z["status"] = np.where(np.isfinite(p), "estimated", "unmeasured_or_constant")
    z["interpretation"] = (
        "within_type_expression_potential_not_proven_autocrine"
        if sender == receiver
        else (
            "nuclear_type_expression_potential_not_proven_intercellular"
            if sender.startswith("Type_") and receiver.startswith("Type_")
            else "expression_potential_not_observed_communication"
        )
    )
    lrtable.append(z)
    results = {}
    for name, A, B, ZZ in [
        ("LR_raw", lr, td, None),
        ("LR_disease_partial", lr, td, Z),
        ("ligand_only", ld, td, None),
        ("ligand_disease_partial", ld, td, Z),
    ]:
        rr, pp = corr(A, B, ZZ)
        results[name] = (rr, pp)
    # Recompute every TF after deleting all measured receptor components from the full expression background.
    rr = np.full((len(LR), NS), np.nan)
    pp = rr.copy()
    G, sw, sw2, sx, sx2, wtx = r["mom"]
    X = r["X"]
    W = r["W"]
    samplepre = r["pre"][rp]
    samplepost = r["post"][rp]
    for receptor, ix in LR.groupby("receptor").groups.items():
        inds = [r["gi"][g] for g in receptor.split("_") if g in r["gi"]]
        ww = W[inds]
        xx = X[inds]
        ac = score_moments(
            G - len(inds),
            sw - ww.sum(0),
            sw2 - (ww * ww).sum(0),
            sx - xx.sum(0),
            sx2 - (xx * xx).sum(0),
            wtx - ww.T @ xx,
        )
        dd = ac[:, samplepost] - ac[:, samplepre]
        a, b = corr(lr[np.array(list(ix))], dd)
        rr[np.array(list(ix))] = a
        pp[np.array(list(ix))] = b
    results["LR_receptor_removed_TF"] = (rr, pp)
    for name, (rho, pv) in results.items():
        np.savez_compressed(D / (name + ".npz"), r=rho, p=pv)
    # A per-pair small truth sample from scipy residual Pearson; includes null and extreme values.
    for name, (rho, pv) in results.items():
        if name == "LR_receptor_removed_TF":
            continue
        finite = np.argwhere(np.isfinite(pv))
        rng = np.random.default_rng(771)
        choose = rng.choice(len(finite), min(20, len(finite)), replace=False)
        for ii in choose:
            a, b = finite[ii]
            xx = (ld if name.startswith("ligand") else lr)[a].copy()
            yy = td[b].copy()
            if "partial" in name:
                xx -= Z @ np.linalg.lstsq(Z, xx, rcond=None)[0]
                yy -= Z @ np.linalg.lstsq(Z, yy, rcond=None)[0]
            actual = stats.pearsonr(xx, yy).statistic
            err = abs(actual - rho[a, b])
            auditcorr.append({"pair": tag, "variant": name, "lr_id": a, "tf_id": b, "r_error": err})
            assert err < 1e-8
    (D / "donors.json").write_text(
        json.dumps(
            {
                "donors": donors,
                "disease": r["disease"][rp].tolist(),
                "n": n,
                "disease_design_rank": int(zrank),
                "LR_shape": list(lr.shape),
                "TF_shape": list(td.shape),
                "row_index": f"resources/regulatory/{scenario}/LR_index.tsv",
                "column_index": f"resources/regulatory/{scenario}/TF_index.tsv",
            }
        ),
        encoding="utf-8",
    )
    np.savez_compressed(D / "donor_deltas.npz", LR=lr, ligand=ld, receptor=rd, TF=td)
    pairs.append(tag)
    print(
        "PAIR_COMPLETE",
        tag,
        n,
        int(np.isfinite(p).sum()),
        int(np.isfinite(results["LR_raw"][1]).sum()),
        flush=True,
    )
L = pd.concat(lrtable, ignore_index=True)
L["BH_all_directions"] = bh(L.PValue)
for _, ix in L.groupby(["sender", "receiver"]).groups.items():
    L.loc[ix, "BH_direction"] = bh(L.loc[ix, "PValue"])
L.to_csv(O / "all_LR_training_results.tsv.gz", sep="\t", index=False)
pd.DataFrame(auditcorr).to_csv(
    R / f"reviews/regulatory/{scenario}/correlation_direct_audit.tsv", sep="\t", index=False
)

# Exact global BH, one complete family per independently defined correlation variant.
hits = []
for name in VARIANTS:
    pv = []
    counts = []
    unique_ligand_rows = np.flatnonzero(~LR.ligand.duplicated())
    ligand_lookup = {l: i for i, l in enumerate(LR.ligand.iloc[unique_ligand_rows])}
    ligand_expansion = np.array([ligand_lookup[l] for l in LR.ligand])
    dedup = name.startswith("ligand")
    for tag in pairs:
        with np.load(O / "correlations" / tag / (name + ".npz")) as q:
            p = q["p"]
            p = p[unique_ligand_rows] if dedup else p
            pv.append(p.ravel())
            counts.append(p.shape)
    allp = np.concatenate(pv)
    del pv
    allq = bh(allp)
    offset = 0
    nhit = 0
    for tag, shape in zip(pairs, counts):
        path = O / "correlations" / tag / (name + ".npz")
        v = np.load(path)
        rr = v["r"]
        pp = v["p"]
        size = int(np.prod(shape))
        qq_unique = allq[offset : offset + size].reshape(shape)
        offset += size
        qq = qq_unique[ligand_expansion] if dedup else qq_unique
        np.savez_compressed(path, r=rr, p=pp, q_global=qq)
        ix = np.argwhere(qq_unique < 0.05)
        nhit += len(ix)
        if len(ix):
            a, b = ix[:, 0], ix[:, 1]
            a = unique_ligand_rows[a] if dedup else a
            h = pd.DataFrame(
                {
                    "pair": tag,
                    "variant": name,
                    "lr_id": a,
                    "tf_id": b,
                    "ligand": LR.ligand.iloc[a].to_numpy(),
                    "receptor": np.full(len(a), "NOT_IN_LIGAND_ONLY_HYPOTHESIS")
                    if dedup
                    else LR.receptor.iloc[a].to_numpy(),
                    "source": np.array(SOURCES)[b],
                    "r": rr[a, b],
                    "PValue": pp[a, b],
                    "BH_global": qq[a, b],
                }
            )
            hits.append(h)
    corrsummary.append(
        {
            "variant": name,
            "planned_slots": len(allp),
            "estimable_tests": int(np.isfinite(allp).sum()),
            "BH05": nhit,
            "minimum_BH": float(np.nanmin(allq)),
        }
    )
    print("GLOBAL_BH_COMPLETE", corrsummary[-1], flush=True)
pd.DataFrame(corrsummary).to_csv(O / "correlation_summary.tsv", sep="\t", index=False)
pd.concat(hits, ignore_index=True).to_csv(
    O / "all_global_BH_significant_correlations.tsv.gz", sep="\t", index=False
) if hits else pd.DataFrame(
    columns=["pair", "variant", "lr_id", "tf_id", "ligand", "receptor", "source", "r", "PValue", "BH_global"]
).to_csv(O / "all_global_BH_significant_correlations.tsv.gz", sep="\t", index=False)
meta = {
    "completed_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
    "types": TYPES,
    "pairs": len(pairs),
    "TF_units": NS,
    "LR_entities": len(LR),
    "variants": VARIANTS,
    "strength_read": False,
    "five_target_gate": False,
    "path_gate": False,
    "TF_global": TF.groupby("method")
    .apply(
        lambda d: {"estimable": int(d.PValue.notna().sum()), "BH05": int((d.BH_all_celltypes < 0.05).sum())},
        include_groups=False,
    )
    .to_dict(),
    "LR_estimable": int(L.PValue.notna().sum()),
    "LR_BH05": int((L.BH_all_directions < 0.05).sum()),
    "correlation_summary": corrsummary,
    "python": platform.python_version(),
    "numpy": np.__version__,
    "pandas": pd.__version__,
    "sources": [str(OLD / "resources/collectri_signed.tsv"), str(OLD / "resources/liana_consensus.tsv")],
    "code_sha256": hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest(),
}
(O / "COMPLETE.json").write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding="utf-8")
print("REGULATORY_COMPLETE", flush=True)
