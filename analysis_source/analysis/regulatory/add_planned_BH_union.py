"""Add complete-resource planned BH without refitting scores/models."""

import pathlib, sys, json, numpy as np, pandas as pd
from npz_storage import save

np.savez_compressed = save
scenario = sys.argv[2] if len(sys.argv) > 2 else "union"
r = pathlib.Path(sys.argv[1])
o = r / f"results/regulatory/{scenario}"
s = pd.read_csv(o / "correlation_summary.tsv", sep="\t")
receipt = []
lr = pd.read_csv(r / f"resources/regulatory/{scenario}/LR_index.tsv", sep="\t")
unique_ligands = np.flatnonzero(~lr.ligand.duplicated())
for z in s.itertuples():
    planned_hits = 0
    for d in sorted((o / "correlations").iterdir()):
        if not d.is_dir():
            continue
        p = d / (z.variant + ".npz")
        a = np.load(p)
        rr = a["r"]
        pp = a["p"]
        qq = a["q_global"]
        qp = np.where(np.isfinite(qq), np.minimum(1, qq * z.planned_slots / z.estimable_tests), 1.0)
        np.savez_compressed(p, r=rr, p=pp, q_global=qq, q_estimable=qq, q_planned=qp)
        unique_q = qp[unique_ligands] if z.variant.startswith("ligand") else qp
        planned_hits += int(np.count_nonzero(unique_q < 0.05))
    receipt.append(
        {
            "variant": z.variant,
            "finite_family": int(z.estimable_tests),
            "resource_family": int(z.planned_slots),
            "planned_BH05": planned_hits,
        }
    )
    print("PLANNED_BH_ADDED", z.variant, flush=True)
for name, group in [("all_TF_training_results.tsv.gz", "method"), ("all_LR_training_results.tsv.gz", None)]:
    d = pd.read_csv(o / name, sep="\t")
    qname = "BH_all_celltypes" if group else "BH_all_directions"
    d["BH_global_estimable"] = d[qname]
    d["BH_global_planned"] = np.nan
    groups = d.groupby(group).groups if group else {"all": d.index}
    for key, ix in groups.items():
        m = d.loc[ix, "PValue"].notna().sum()
        M = len(ix)
        d.loc[ix, "BH_global_planned"] = np.where(
            d.loc[ix, qname].notna(), np.minimum(1, d.loc[ix, qname] * M / m), 1.0
        )
    d.to_csv(o / name, sep="\t", index=False)
(o / "BH_denominator_definition.json").write_text(
    json.dumps(
        {
            "families": receipt,
            "formula": "For finite hypotheses BH_planned = min(1, BH_estimable*M/m), equivalent to adding M-m P=1 placeholders. Raw P and estimable q remain NA for unmeasured tests; planned q is 1.",
            "ligand_only": "M and m count unique ligand-TF-per-cellpair; repeated receptor rows are representations only.",
        },
        indent=2,
    )
)
