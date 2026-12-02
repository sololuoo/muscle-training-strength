"""Numeric sentinels from the published model table, evaluated only after complete fitting."""

import math
import pandas as pd


def check(products):
    strength = pd.read_csv(products / "strength_all.tsv", sep="\t")
    training = pd.read_csv(products / "training_all.tsv", sep="\t")
    planned = {"expanded": 3197, "github": 3197, "author": 2883}
    for layer, count in planned.items():
        if (
            len(strength[strength.layer.eq(layer)]) != 4 * count
            or len(training[training.layer.eq(layer)]) != 3 * count
        ):
            raise ValueError(f"Incomplete protein feature family: {layer}")
    target = strength.loc[
        strength.layer.eq("expanded") & strength.fiber.eq("II") & strength.feature_id.eq("P35637")
    ].set_index("variant")
    expected = {
        "n": 22,
        "effect": 10.2130579474,
        "effect_CI_low": 6.636698512,
        "effect_CI_high": 13.9093605824,
        "PValue": 0.000007603150351998,
        "BH_both_fibers": 0.04861454335,
        "wild_PValue": 0.0003,
        "wild_BH_both_fibers": 0.9591,
        "LOO_estimable": 22,
        "LOO_same_sign": 1,
    }
    for key, value in expected.items():
        actual = target.loc["primary", key]
        if not math.isclose(actual, value, abs_tol=1e-10, rel_tol=2e-7):
            raise ValueError(f"FUS type II {key}: observed {actual}, expected {value}")
    if not math.isclose(target.loc["baseline_protein", "effect"], 6.374939009, rel_tol=1e-8):
        raise ValueError("Baseline expression sensitivity differs")
    return dict(
        family_sizes=planned,
        strength_rows=len(strength),
        training_rows=len(training),
        FUS_type_II={k: float(target.loc["primary", k]) for k in expected},
        baseline_adjusted_FUS_effect=float(target.loc["baseline_protein", "effect"]),
    )
