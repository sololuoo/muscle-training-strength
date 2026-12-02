"""Same-label sensitivity removes BOTH ligand and receptor inputs from TF background."""

import pathlib, sys, json, numpy as np, pandas as pd
from scipy import stats
from npz_storage import save

np.savez_compressed = save
scenario = sys.argv[2] if len(sys.argv) > 2 else "union"
R = pathlib.Path(sys.argv[1])
O = R / f"results/regulatory/{scenario}"
LR = pd.read_csv(R / f"resources/regulatory/{scenario}/LR_index.tsv", sep="\t")
TF = pd.read_csv(R / f"resources/regulatory/{scenario}/TF_index.tsv", sep="\t")
net = pd.read_csv(R / f"resources/regulatory/{scenario}/collectri_signed.tsv", sep="\t")
types = json.loads((O / "COMPLETE.json").read_text())["types"]
NS = len(TF)
SI = dict(zip(TF.source, TF.tf_id))
pv = []
audits = []
for ct in types:
    D = O / "correlations" / (ct + "__" + ct)
    x = pd.read_csv(O / f"expression/{ct}_expression.tsv.gz", sep="\t", index_col=0)
    m = pd.read_csv(O / f"expression/{ct}_samples.tsv", sep="\t")
    X = x.loc[:, m.pseudobulk_id].to_numpy()
    gi = {g: i for i, g in enumerate(x.index)}
    W = np.zeros((len(x), NS))
    for z in net.itertuples():
        if z.target in gi:
            W[gi[z.target], SI[z.source]] = z.weight
    info = json.loads((D / "donors.json").read_text())
    ix = m.reset_index().set_index(["donor_id", "trained_status"])["index"]
    pre = np.array([ix.loc[(d, "Untrained")] for d in info["donors"]])
    post = np.array([ix.loc[(d, "Trained")] for d in info["donors"]])
    ld = np.load(D / "donor_deltas.npz")["LR"]
    n = len(pre)
    sx = X.sum(0)
    sx2 = (X * X).sum(0)
    sw = W.sum(0)
    sw2 = (W * W).sum(0)
    wtx = W.T @ X
    rr = np.full((len(LR), NS), np.nan)
    pp = rr.copy()
    for z in LR.itertuples():
        rm = [gi[g] for g in set(z.ligand.split("_") + z.receptor.split("_")) if g in gi]
        A = W[rm]
        B = X[rm]
        G = len(X) - len(rm)
        ww = sw - A.sum(0)
        w2 = sw2 - (A * A).sum(0)
        xx = sx - B.sum(0)
        x2 = sx2 - (B * B).sum(0)
        wx = wtx - A.T @ B
        num = wx - ww[:, None] * xx[None, :] / G
        den = (
            np.sqrt(np.maximum(w2 - ww * ww / G, 0))[:, None]
            * np.sqrt(np.maximum(x2 - xx * xx / G, 0))[None, :]
        )
        rc = np.divide(num, den, out=np.full(num.shape, np.nan), where=den > 0)
        rc = np.clip(rc, -1 + 1e-12, 1 - 1e-12)
        ac = rc * np.sqrt((G - 2) / (1 - rc * rc))
        d = ac[:, post] - ac[:, pre]
        a = ld[z.lr_id] - ld[z.lr_id].mean()
        b = d - d.mean(1)[:, None]
        de = np.sqrt((a * a).sum() * (b * b).sum(1))
        rho = np.divide(b @ a, de, out=np.full(NS, np.nan), where=de > 0)
        rho = np.clip(rho, -1 + 1e-12, 1 - 1e-12)
        p = 2 * stats.t.sf(abs(rho) * np.sqrt((n - 2) / (1 - rho * rho)), n - 2)
        rr[z.lr_id] = rho
        pp[z.lr_id] = p
        if z.lr_id % 400 == 0 and np.isfinite(p).any():
            j = np.flatnonzero(np.isfinite(p))[0]
            keep = np.ones(len(X), bool)
            keep[rm] = False
            dd = []
            for a0, b0 in zip(pre, post):
                aa = stats.linregress(W[keep, j], X[keep, a0])
                bb = stats.linregress(W[keep, j], X[keep, b0])
                dd.append(bb.slope / bb.stderr - aa.slope / aa.stderr)
            truth = stats.pearsonr(ld[z.lr_id], dd).statistic
            err = abs(truth - rho[j])
            assert err < 1e-7
            audits.append({"cell_type": ct, "lr_id": z.lr_id, "tf_id": int(j), "r_error": err})
    np.savez_compressed(D / "self_ligand_receptor_removed_TF.npz", r=rr, p=pp)
    pv.append(pp.ravel())
    print("SELF_BOTH_REMOVED", ct, flush=True)
allp = np.concatenate(pv)
ok = np.isfinite(allp)
q = np.full(allp.shape, np.nan)
q[ok] = stats.false_discovery_control(allp[ok])
qp = np.ones(allp.shape)
qp[ok] = np.minimum(1, q[ok] * len(allp) / ok.sum())
off = 0
hits = []
for ct in types:
    D = O / "correlations" / (ct + "__" + ct)
    path = D / "self_ligand_receptor_removed_TF.npz"
    a = np.load(path)
    shape = a["p"].shape
    n0 = a["p"].size
    qq = q[off : off + n0].reshape(shape)
    qqp = qp[off : off + n0].reshape(shape)
    off += n0
    np.savez_compressed(path, r=a["r"], p=a["p"], q_global=qq, q_estimable=qq, q_planned=qqp)
    i, j = np.where(qq < 0.05)
    if len(i):
        hits.append(
            pd.DataFrame(
                {
                    "cell_type": ct,
                    "lr_id": i,
                    "ligand": LR.ligand.iloc[i].to_numpy(),
                    "receptor": LR.receptor.iloc[i].to_numpy(),
                    "source": TF.source.iloc[j].to_numpy(),
                    "r": a["r"][i, j],
                    "PValue": a["p"][i, j],
                    "BH_estimable": qq[i, j],
                    "BH_planned": qqp[i, j],
                }
            )
        )
pd.DataFrame(audits).to_csv(
    R / f"reviews/regulatory/{scenario}/self_both_removed_direct_audit.tsv", sep="\t", index=False
)
pd.concat(hits, ignore_index=True).to_csv(
    O / "self_both_removed_BH_hits.tsv.gz", sep="\t", index=False
) if hits else None
(O / "self_shared_input_summary.json").write_text(
    json.dumps(
        {
            "planned_slots": len(allp),
            "estimable": int(ok.sum()),
            "BH_estimable05": int((q < 0.05).sum()),
            "BH_planned05": int((qp < 0.05).sum()),
            "scope": "seven same-type domains only; no true autocrine inference",
            "removal": "all measured ligand and receptor components removed from entire TF background",
            "residual_dependency": "same donor and cell-type state; other shared genes; not independent validation",
            "direct_OLS_checks": len(audits),
        },
        indent=2,
    )
)
print("SELF_SENSITIVITY_COMPLETE", flush=True)
