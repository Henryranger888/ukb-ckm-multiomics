"""Re-rank multi-trait proteins across 5,000 independent sets of hub weights."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def run(data_dir):
    folder = data_dir / "figure5"
    hubs = pd.read_csv(folder / "hub_scores_multi_trait.csv").sort_values("protein")
    components = ["DD", "TD", "SS", "EE"]
    values = hubs[components].to_numpy(dtype=float)
    if hubs.empty or hubs["protein"].isna().any() or not hubs["protein"].is_unique:
        raise ValueError("Expected one score per multi-trait protein.")
    strengths = hubs[["S_Kidney", "S_Glycemic", "S_BP", "S_Lipid"]].to_numpy(dtype=float)
    ss = np.log1p(strengths) @ [1, 1, 1, 0.25]
    if (
        not np.isfinite(values).all()
        or not np.allclose(ss, hubs["SS"], rtol=0, atol=1e-10)
        or not np.allclose(values @ [2, 2, 1, 0.2], hubs["Hub"], rtol=0, atol=1e-10)
    ):
        raise ValueError("Use the full-precision component scores from Figure 5B.")

    # The lipid weight, log transform and domain edge caps stay fixed.
    rng = np.random.Generator(np.random.PCG64(20261214))
    weights = rng.uniform(0, 1, size=(5000, 4))
    scores = weights @ values.T

    # Each draw uses the same weights for all proteins. Break ties alphabetically.
    order = np.argsort(-scores, axis=1, kind="stable")
    ranks = 1 + np.argsort(order, axis=1)
    summary = pd.DataFrame({
        "protein": hubs["protein"].to_numpy(),
        "top4_pct": 100 * (ranks <= 4).mean(axis=0),
        "top5_pct": 100 * (ranks <= 5).mean(axis=0),
        "min_rank": ranks.min(axis=0),
        "median_rank": np.median(ranks, axis=0),
        "max_rank": ranks.max(axis=0),
    })

    draw = np.arange(1, len(weights) + 1)
    pd.DataFrame(weights, columns=components).assign(draw=draw).to_csv(
        folder / "hub_weights.csv", index=False
    )
    pd.DataFrame(ranks, columns=hubs["protein"]).assign(draw=draw).to_csv(
        folder / "hub_ranks.csv", index=False
    )
    summary.sort_values(["median_rank", "protein"]).to_csv(
        folder / "hub_stability.csv", index=False
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "data_dir", type=Path, nargs="?", default=Path("/path/to/data/ukb_analysis")
    )
    run(parser.parse_args().data_dir)
