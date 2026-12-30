"""Supplementary Figure 3. Refit two medication-only definitions on the original T2DM risk set."""

from argparse import ArgumentParser
from pathlib import Path

import numpy as np
import pandas as pd

from ukb_models import BASE, run


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "matrix", type=Path, help="Olink T2DM parquet with eid, event and time in years"
    )
    parser.add_argument("groups", type=Path, help="Medication indicators indexed by the same eid")
    parser.add_argument("primary", type=Path, help="S17.csv")
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    primary = pd.read_csv(args.primary).set_index("feature", verify_integrity=True)
    features = primary.index.tolist()
    columns = ["eid", "event", "time", "smoking_status", *BASE, *features]
    df = pd.read_parquet(args.matrix, columns=columns).set_index("eid", verify_integrity=True)
    flags = pd.read_parquet(args.groups).set_index("eid", verify_integrity=True)
    if df.index.hasnans or flags.index.hasnans or len(df.index.symmetric_difference(flags.index)):
        raise ValueError("Medication and primary risk sets must match by participant")
    flags = flags.loc[df.index]
    np.testing.assert_allclose(flags.time, df.time)
    np.testing.assert_array_equal(flags.event, df.event)
    df["days"] = np.rint(df.time * 365.25).astype(int)
    np.testing.assert_allclose(df.days, df.time * 365.25)
    for key in ["drug_any", "no_other", "dm_specific"]:
        if not flags[key].isin([0, 1]).all():
            raise ValueError(f"Expected complete binary flags for {key}")
    only = flags.drug_any.eq(1) & flags.no_other.eq(1)
    if df.loc[only, "event"].ne(0).any():
        raise ValueError("A medication-only participant already has a primary event")
    specific = only & flags.dm_specific.eq(1)
    args.out.mkdir(parents=True, exist_ok=True)
    for name in ["D0_primary", "D2_reclass_missed", "D3_excl_drugonly"]:
        sample = df
        if name.startswith("D2"):
            sample = df.copy(deep=False)
            sample["event"] = df.event.mask(specific, 1)
        elif name.startswith("D3"):
            sample = df.loc[~only]
        result = (
            run(sample, features, "olink", "t2dm", fast=True).set_index("feature").loc[features]
        )
        if name == "D0_primary":
            for col in ["beta", "se", "hr", "n", "events", "p", "q"]:
                np.testing.assert_allclose(result[col], primary[col], rtol=1e-6, atol=1e-9)
            result = primary
        result.to_csv(args.out / (name + "_unpenalized.csv"))
        print(name, result.n.iloc[0], result.events.iloc[0], result.beta.corr(primary.beta))


if __name__ == "__main__":
    main()
