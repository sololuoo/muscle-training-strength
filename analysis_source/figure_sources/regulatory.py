"""Rebuild the Figure 6 regulatory tables from the complete E-MTAB-15009 union models."""
import argparse
import json
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


VARIANTS = ("LR_raw", "LR_disease_partial", "LR_receptor_removed_TF",
            "ligand_only", "ligand_disease_partial")
KEY = ["pair", "lr_id", "tf_id", "ligand", "receptor", "source"]
XY = ["relation", "donor_id", "disease", "LR_expression_potential_change",
      "receiver_target_response_change"]
CI_METHOD = "approximate Fisher-z, n-rank(Z)-2; unavailable when nonpositive"
DIAGNOSTIC_SOURCE = "existing full model-specific CI and LOO; q from new unified 49-direction family"


def read(path, **kwargs):
    return pd.read_csv(path, sep="\t", **kwargs)


def write(frame, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, sep="\t", index=False)


@lru_cache(maxsize=7)
def expression(directory, cell):
    frame = read(directory / f"{cell}_expression.tsv.gz", index_col=0)
    samples = read(directory / f"{cell}_samples.tsv")
    samples_by_donor = samples.set_index(["donor_id", "trained_status"])
    if not frame.index.is_unique or not samples.pseudobulk_id.is_unique or not samples_by_donor.index.is_unique:
        raise ValueError(f"Ambiguous gene or sample index for {cell}")
    return frame.loc[:, samples.pseudobulk_id], samples_by_donor


def donor_difference(values, samples, donors, disease):
    """Trained minus contralateral untrained leg at the terminal visit."""
    conditions = []
    for status in ("Trained", "Untrained"):
        rows = samples.loc[[(d, status) for d in donors]]
        if rows.disease_group.tolist() != disease:
            raise ValueError("Disease labels disagree between model and sample key")
        conditions.append(values.loc[rows.pseudobulk_id].to_numpy(dtype=float))
    return conditions[0] - conditions[1]


def donor_results(row, directory, network, model_x, info):
    sender, receiver = row.pair.split("__")
    source_expr, source_samples = expression(directory, sender)
    target_expr, target_samples = expression(directory, receiver)
    ligand = set(row.ligand.split("_"))
    receptor = set(row.receptor.split("_"))
    donors, disease = info["donors"], info["disease"]
    # A complex's potential is its lowest expressed component, independently per sample.
    ld = donor_difference(source_expr.loc[sorted(ligand)].min(), source_samples, donors, disease)
    rd = donor_difference(target_expr.loc[sorted(receptor)].min(), target_samples, donors, disease)
    np.testing.assert_allclose((ld + rd) / 2, model_x, rtol=1e-11, atol=1e-12)
    removed = (ligand | receptor) if sender == receiver else receptor
    targets = network.loc[(network.source == row.source) & network.target.isin(target_expr.index)]
    measured = targets.set_index("target").weight.sort_index()
    if not measured.index.is_unique:
        raise ValueError(f"Duplicate signed target for {row.source}")
    kept = measured.loc[~measured.index.isin(removed)]
    # Drop measured shared components from the entire regression background, even non-targets.
    background = target_expr.loc[~target_expr.index.isin(removed)]
    weights = kept.reindex(background.index).fillna(0).to_numpy(dtype=float)
    scores = {}
    for sample, values in background.items():
        fit = stats.linregress(weights, values)
        scores[sample] = fit.slope / fit.stderr
    y = donor_difference(pd.Series(scores), target_samples, donors, disease)
    correlation, pvalue = stats.pearsonr(model_x, y)
    np.testing.assert_allclose([correlation, pvalue], [row.r, row.PValue], rtol=1e-8, atol=1e-14)
    loo = np.array([stats.pearsonr(np.delete(model_x, i), np.delete(y, i)).statistic
                    for i in range(len(y))])
    finite = loo[np.isfinite(loo)]
    n = len(donors)
    # The shared-input statistic uses the intercept-only nuisance design.
    nuisance_rank = 1
    width = stats.norm.ppf(.975) / np.sqrt(n - nuisance_rank - 2)
    lo, hi = np.tanh(np.arctanh(np.clip(correlation, -1 + 1e-12, 1 - 1e-12)) + np.array([-width, width]))
    diagnostics = {
        "n": n, "n_Control": disease.count("Control"), "n_T2D": disease.count("T2D"),
        "nuisance_rank": nuisance_rank, "CI_low": lo, "CI_high": hi, "CI_method": CI_METHOD,
        "LOO_estimable": len(finite), "LOO_min": finite.min(), "LOO_max": finite.max(),
        "LOO_same_sign": np.mean(np.sign(finite) == np.sign(correlation)), "diagnostic_r": correlation,
        "diagnostic_source": DIAGNOSTIC_SOURCE, "signed_targets_before": len(measured),
        "signed_targets_after": len(kept), "removed_target_members": ";".join(measured.index.intersection(removed).sort_values()),
        "remaining_signed_members": ";".join(f"{target}:{weight:g}" for target, weight in kept.items()),
    }
    coordinates = pd.DataFrame(dict(zip(XY, ["|".join([row.pair, row.ligand, row.receptor, row.source]),
                                              donors, disease, model_x, y])))
    coordinates["LOO_r_if_donor_removed"] = loo
    coordinates["ligand_change"] = ld
    coordinates["receptor_change"] = rd
    coordinates["measured_background_genes_removed"] = ";".join(sorted(removed.intersection(target_expr.index)))
    return diagnostics, coordinates


def select_matrix(path, indices, names):
    with np.load(path, allow_pickle=False) as matrix:
        return {name: matrix[name][indices] for name in names}


def rebuild(regulatory, render_inputs, audit_dir=None):
    resource = regulatory / "resources/regulatory/union"
    union = regulatory / "results/regulatory/union"
    summary = json.loads((union / "unified_shared_input_summary.json").read_text())
    directions = [p for p in (union / "correlations").iterdir() if p.is_dir()]
    if len(directions) != 49 or summary["planned"] != 271882380:
        raise ValueError("Expected all 49 directions and 271,882,380 planned tests")
    hits = read(union / "unified_shared_input_BH_hits.tsv.gz").rename(columns={"source_variant": "variant"})
    relations = (hits.loc[hits.BH_planned.lt(.05)].sort_values(["pair", "lr_id", "tf_id"])
                 .reset_index(drop=True))
    if len(relations) != 24 or len(relations) != summary["BH_planned05"] or relations.duplicated(KEY).any():
        raise ValueError("The full-resource family does not reproduce the 24 distinct relationships")
    network = read(resource / "collectri_signed.tsv")
    lr_index, tf_index = read(resource / "LR_index.tsv"), read(resource / "TF_index.tsv")
    diagnostic_rows, donor_tables, variant_tables = [], [], []
    for pair, rows in relations.groupby("pair", sort=True):
        pair_dir = union / "correlations" / pair
        sender, receiver = pair.split("__")
        model = "self_ligand_receptor_removed_TF" if sender == receiver else "LR_receptor_removed_TF"
        if set(rows.variant) != {model}:
            raise ValueError(f"Unexpected shared-input model for {pair}")
        indices = (rows.lr_id.to_numpy(), rows.tf_id.to_numpy())
        if (not np.array_equal(lr_index.iloc[indices[0]][["ligand", "receptor"]], rows[["ligand", "receptor"]])
                or not np.array_equal(tf_index.iloc[indices[1]].source, rows.source)):
            raise ValueError(f"Public entity indices disagree with the full models for {pair}")
        primary = select_matrix(pair_dir / f"{model}.npz", indices, ["r", "p"])
        unified = select_matrix(pair_dir / "unified_shared_input_BH.npz", indices, ["q_estimable", "q_planned"])
        for values, field in ((primary["r"], "r"), (primary["p"], "PValue"),
                              (unified["q_estimable"], "BH_estimable"), (unified["q_planned"], "BH_planned")):
            np.testing.assert_allclose(values, rows[field], rtol=1e-8, atol=1e-15)
        info = json.loads((pair_dir / "donors.json").read_text())
        with np.load(pair_dir / "donor_deltas.npz", allow_pickle=False) as deltas:
            x = deltas["LR"][indices[0]]
        for row, model_x in zip(rows.itertuples(), x):
            stats_row, donors = donor_results(row, union / "expression", network, model_x, info)
            diagnostic_rows.append(stats_row)
            donors.insert(0, "relation_id", f"R{row.Index+1:02d}")
            donor_tables.append(donors)
        for variant in VARIANTS:
            values = select_matrix(pair_dir / f"{variant}.npz", indices, ["r", "p", "q_estimable", "q_planned"])
            variant_tables.append(rows[KEY].assign(variant=variant, **values))
    relations = pd.concat([relations, pd.DataFrame(diagnostic_rows)], axis=1)
    relations["relation_id"] = [f"R{i:02d}" for i in range(1, len(relations) + 1)]
    coordinates = pd.concat(donor_tables, ignore_index=True)
    dest = render_inputs / "source_data/fig6"
    write(relations, dest / "regulatory_all24_relations_unchanged.tsv")
    write(pd.concat(variant_tables), dest / "regulatory_all24_five_variants.tsv")
    edges = relations.rename(columns={"relation_id": "id", "source": "target_response", "r": "correlation",
                                      "BH_planned": "q", "signed_targets_after": "n_targets"})
    edges[["sender", "receiver"]] = edges.pair.str.split("__", expand=True)
    edges = edges[["id", "sender", "receiver", "ligand", "receptor", "target_response", "correlation", "q", "n_targets"]]
    write(edges, dest / "regulatory_network_edges.tsv")
    groups = edges.assign(sign=np.where(edges.correlation > 0, "positive", "negative"))
    routes = groups.groupby(["sender", "receiver", "sign"]).size().rename("n").reset_index()
    write(routes, dest / "Fig6B_grouped_edges.tsv")
    write(coordinates.loc[coordinates.relation_id.isin(["R01", "R04"]), XY],
          dest / "regulatory_illustrative_donor_coordinates.tsv")
    if audit_dir:
        write(coordinates, audit_dir / "all24_donor_coordinates_and_LOO.tsv")
        write(coordinates.loc[coordinates.relation_id.eq("R16")], audit_dir / "R16_donor_coordinates.tsv")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--regulatory", type=Path, required=True, help="Root containing resources/ and results/")
    parser.add_argument("--render-inputs", type=Path, required=True)
    parser.add_argument("--audit-dir", type=Path, help="Optional per-donor coordinates and leave-one-donor-out results")
    args = parser.parse_args()
    rebuild(args.regulatory, args.render_inputs, args.audit_dir)


if __name__ == "__main__":
    main()

