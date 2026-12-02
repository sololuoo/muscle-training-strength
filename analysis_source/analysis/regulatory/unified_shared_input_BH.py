"""One 49-direction FDR family: delete receptor, and also ligand for same-type pairs."""

import pathlib, sys, json, numpy as np, pandas as pd
from scipy import stats
from npz_storage import save

R = pathlib.Path(sys.argv[1])
scenario = sys.argv[2] if len(sys.argv) > 2 else ""
O = R / "results/regulatory" / scenario
RES = R / "resources/regulatory" / scenario
LR = pd.read_csv(RES / "LR_index.tsv", sep="\t")
TF = pd.read_csv(RES / "TF_index.tsv", sep="\t")
dirs = sorted(d for d in (O / "correlations").iterdir() if d.is_dir())
assert len(dirs) == 49
ps = []
sources = []
for d in dirs:
    s, r = d.name.split("__")
    source = "self_ligand_receptor_removed_TF" if s == r else "LR_receptor_removed_TF"
    a = np.load(d / (source + ".npz"))
    p = a["p"]
    ps.append(p.ravel())
    sources.append(
        {
            "pair": d.name,
            "source_r_p_file": source + ".npz",
            "q_file": "unified_shared_input_BH.npz",
            "shape": list(p.shape),
        }
    )
p = np.concatenate(ps)
del ps
valid = np.isfinite(p)
q = np.full(p.shape, np.nan)
q[valid] = stats.false_discovery_control(p[valid])
qp = np.ones(p.shape)
qp[valid] = np.minimum(1, q[valid] * len(p) / valid.sum())
off = 0
hits = []
for d, z in zip(dirs, sources):
    n = int(np.prod(z["shape"]))
    qq = q[off : off + n].reshape(z["shape"])
    qqp = qp[off : off + n].reshape(z["shape"])
    off += n
    save(d / "unified_shared_input_BH.npz", q_estimable=qq, q_planned=qqp)
    i, j = np.where(qq < 0.05)
    a = np.load(d / z["source_r_p_file"])
    if len(i):
        hits.append(
            pd.DataFrame(
                {
                    "pair": d.name,
                    "source_variant": z["source_r_p_file"].replace(".npz", ""),
                    "lr_id": i,
                    "tf_id": j,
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
H = pd.concat(hits, ignore_index=True) if hits else pd.DataFrame()
H.to_csv(O / "unified_shared_input_BH_hits.tsv.gz", sep="\t", index=False)
# Full-family independent manual BH value check.
v = p[valid]
order = np.argsort(v)
manual = np.minimum.accumulate((v[order] * len(v) / np.arange(1, len(v) + 1))[::-1])[::-1]
manual = np.minimum(manual, 1)
err = float(np.max(abs(manual - q[valid][order])))
assert err < 1e-10
out = {
    "scope": "49 directions, complete same finite/global resource domains; no prior path admission",
    "planned": len(p),
    "estimable": int(valid.sum()),
    "BH_estimable05": int(sum(q < 0.05)),
    "BH_planned05": int(sum(qp < 0.05)),
    "manual_BH_max_error": err,
    "self_rule": "delete measured ligand and receptor components from entire TF background",
    "different_type_rule": "delete measured receptor components; sender ligand measured in another annotation",
    "primary_matrices_modified": False,
    "not_causal": "shared donor/cell-state and other shared genes remain; not proof of communication",
}
(O / "unified_shared_input_summary.json").write_text(json.dumps(out, indent=2))
(O / "unified_shared_input_sources.json").write_text(json.dumps(sources, indent=2))
print(json.dumps(out), flush=True)
