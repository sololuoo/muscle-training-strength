import pathlib, sys, json, time, itertools, os
import numpy as np, pandas as pd
from scipy import stats

R = pathlib.Path(sys.argv[1])
O = R / "results/protein"
OUT = O / os.environ.get("PROTEIN_OUTPUT_SUBDIR", "")
OUT.mkdir(exist_ok=True)
people = pd.read_csv(O / "people_reused.tsv", sep="\t")
rng = np.random.default_rng(20261106)
signs = rng.choice([-1.0, 1.0], size=(len(people), 9999))
np.save(R / "resources/protein/wild_signs_9999.npy", signs)


def fit(X, y):
    n, p = X.shape
    if n <= p or np.linalg.matrix_rank(X) < p:
        return None
    A = np.linalg.pinv(X)
    beta = A @ y
    res = y - X @ beta
    hat = np.sum(X * A.T, axis=1)
    if np.any(1 - hat <= 1e-12):
        return None
    cov = (A * (res / (1 - hat)) ** 2) @ A.T
    se = np.sqrt(max(cov[-1, -1], 0))
    df = n - p
    if not np.isfinite(se) or se <= 0:
        return None
    t = beta[-1] / se
    crit = stats.t.ppf(0.975, df)
    mse = np.sum(res**2) / df
    return dict(
        beta=beta[-1],
        SE=se,
        df=df,
        t=t,
        PValue=2 * stats.t.sf(abs(t), df),
        CI_low=beta[-1] - crit * se,
        CI_high=beta[-1] + crit * se,
        max_hat=max(hat),
        condition_number=np.linalg.cond(X),
        A=A,
        res=res,
        hat=hat,
        all_beta=beta,
        Cook=(res**2 / (p * mse)) * hat / (1 - hat) ** 2 if mse > 0 else np.zeros(n),
    )


def wild(X, y, f, ids):
    Z = X[:, :-1]
    AZ = np.linalg.pinv(Z)
    null = Z @ (AZ @ y)
    h0 = np.sum(Z * AZ.T, axis=1)
    e0 = (y - null) / np.sqrt(1 - h0)
    n = len(y)
    if n <= 13:
        S = np.asarray(list(itertools.product([-1.0, 1.0], repeat=n))).T
        exact = True
    else:
        S = signs[ids]
        exact = False
    YY = null[:, None] + e0[:, None] * S
    bb = f["A"] @ YY
    rr = YY - X @ bb
    ss = np.sqrt(np.sum((f["A"][-1, :, None] * rr / (1 - f["hat"][:, None])) ** 2, axis=0))
    tt = np.divide(bb[-1], ss, out=np.full_like(ss, np.nan), where=ss > 0)
    good = np.isfinite(tt)
    count = np.sum(np.abs(tt[good]) >= abs(f["t"]) - 1e-12)
    # Plus-one also for the full sign spectrum: this is approximate residual wild,
    # not an exact randomization test. Invalid studentizations are not discarded.
    return (
        ((count + 1) / (S.shape[1] + 1)) if good.all() else np.nan,
        int(good.sum()),
        "Rademacher full-sign null wild plus-one; not a randomization-exact test"
        if exact
        else "Rademacher9999 null wild HC2 residual/HC3 studentization; Monte Carlo",
    )


def bh(v):
    return stats.false_discovery_control(np.where(np.isfinite(v), v, 1.0), method="bh")


rows = []
loo = []
infl = []
start = time.time()
for layer in os.environ.get("PROTEIN_LAYERS", "expanded,author").split(","):
    ann = pd.read_csv(O / f"{layer}_annotation.tsv", sep="\t").set_index("feature_id")
    for fiber in ["I", "II"]:
        d = pd.read_csv(O / f"{layer}_{fiber}_delta.tsv.gz", sep="\t", index_col=0)
        pre = pd.read_csv(O / f"{layer}_{fiber}_pre.tsv.gz", sep="\t", index_col=0)
        assert list(map(int, d.columns)) == list(people.id)
        for k, (fid, rv) in enumerate(d.iterrows()):
            if k % 250 == 0:
                print(layer, fiber, k, "elapsed", round(time.time() - start), flush=True)
            vec = rv.to_numpy(float)
            x0 = pre.loc[fid].to_numpy(float)
            mask = np.isfinite(vec)
            ids = np.flatnonzero(mask)
            n = len(ids)
            base = {
                "layer": layer,
                "fiber": fiber,
                "feature_id": fid,
                "gene_symbol": ann.loc[fid, "gene_symbol"],
                "n": n,
            }
            if n < 2 or not np.isfinite(np.std(vec[mask], ddof=1)) or np.std(vec[mask], ddof=1) == 0:
                for variant in ["primary", "baseline_protein"]:
                    rows.append(
                        {
                            **base,
                            "variant": variant,
                            "status": "constant_or_insufficient_delta",
                            "PValue": np.nan,
                        }
                    )
                continue
            scale = np.std(vec[mask], ddof=1)
            x = (vec[mask] - np.mean(vec[mask])) / scale
            y = people.ln_F1.to_numpy()[mask]
            Z = np.c_[np.ones(n), people.ln_F0.to_numpy()[mask], people.sex_male.to_numpy()[mask]]
            for variant in ["primary", "baseline_protein"]:
                X = np.c_[Z, x] if variant == "primary" else np.c_[Z, x0[mask] - np.mean(x0[mask]), x]
                f = fit(X, y)
                row = {
                    **base,
                    "variant": variant,
                    "delta_SD": scale,
                    "status": "estimated" if f else "mathematically_nonestimable_rank_df_or_HC3",
                    "PValue": np.nan,
                }
                if f:
                    row.update({key: val for key, val in f.items() if np.isscalar(val)})
                    row["effect"] = 100 * np.expm1(f["beta"])
                    row["effect_CI_low"] = 100 * np.expm1(f["CI_low"])
                    row["effect_CI_high"] = 100 * np.expm1(f["CI_high"])
                    if variant == "primary":
                        row["wild_PValue"], row["wild_valid_draws"], row["wild_method"] = wild(X, y, f, ids)
                        attempts = 2**n if n <= 13 else 9999
                        row["wild_attempted_draws"] = attempts
                        row["wild_invalid_draws"] = attempts - row["wild_valid_draws"]
                        row["wild_resolution"] = 1 / (attempts + 1)
                        row["wild_extreme_count"] = (
                            round(row["wild_PValue"] * (attempts + 1) - 1)
                            if np.isfinite(row["wild_PValue"])
                            else np.nan
                        )
                        lv = []
                        for j, person in enumerate(people.id.to_numpy()[mask]):
                            keep = np.arange(n) != j
                            v = fit(X[keep], y[keep])
                            beta = v["beta"] if v else np.nan
                            lv.append(beta)
                            loo.append(
                                {
                                    **base,
                                    "omitted_id": person,
                                    "beta": beta,
                                    "status": "estimated" if v else "nonestimable",
                                }
                            )
                            infl.append(
                                {
                                    **base,
                                    "id": person,
                                    "x_standardized": x[j],
                                    "logF0": Z[j, 1],
                                    "logF1": y[j],
                                    "sex_male": Z[j, 2],
                                    "residual": f["res"][j],
                                    "hat": f["hat"][j],
                                    "Cook": f["Cook"][j],
                                }
                            )
                        arr = np.array(lv)
                        row["LOO_estimable"] = np.isfinite(arr).sum()
                        row["LOO_same_sign"] = (
                            np.mean(np.sign(arr[np.isfinite(arr)]) == np.sign(f["beta"]))
                            if np.isfinite(arr).any()
                            else np.nan
                        )
                        row["LOO_beta_min"] = np.nanmin(arr)
                        row["LOO_beta_max"] = np.nanmax(arr)
                rows.append(row)
        pd.DataFrame(rows).to_csv(OUT / "strength_partial_checkpoint.tsv", sep="\t", index=False)
z = pd.DataFrame(rows)
for (_, _, _), ix in z.groupby(["layer", "fiber", "variant"]).groups.items():
    z.loc[ix, "BH_within"] = bh(z.loc[ix, "PValue"].to_numpy())
    if z.loc[ix, "variant"].iloc[0] == "primary":
        z.loc[ix, "wild_BH_within"] = bh(z.loc[ix, "wild_PValue"].to_numpy())
for (_, _), ix in z.groupby(["layer", "variant"]).groups.items():
    z.loc[ix, "BH_both_fibers"] = bh(z.loc[ix, "PValue"].to_numpy())
    if z.loc[ix, "variant"].iloc[0] == "primary":
        z.loc[ix, "wild_BH_both_fibers"] = bh(z.loc[ix, "wild_PValue"].to_numpy())
z.to_csv(OUT / "strength_all.tsv", sep="\t", index=False)
pd.DataFrame(loo).to_csv(OUT / "strength_LOO.tsv.gz", sep="\t", index=False)
pd.DataFrame(infl).to_csv(OUT / "strength_influence.tsv.gz", sep="\t", index=False)
sm = (
    z.groupby(["layer", "fiber", "variant"])
    .agg(
        planned=("feature_id", "size"),
        estimated=("PValue", "count"),
        nominal=("PValue", lambda x: (x < 0.05).sum()),
        BH05=("BH_within", lambda x: (x < 0.05).sum()),
        wild_BH05=("wild_BH_within", lambda x: (x < 0.05).sum()),
    )
    .reset_index()
)
sm.to_csv(OUT / "strength_summary.tsv", sep="\t", index=False)
print(sm.to_string(index=False))
(OUT / "strength_COMPLETE.json").write_text(
    json.dumps(
        {
            "rows": len(z),
            "LOO_rows": len(loo),
            "elapsed_seconds": time.time() - start,
            "seed": 20261106,
            "draws": 9999,
        },
        indent=2,
    )
)
