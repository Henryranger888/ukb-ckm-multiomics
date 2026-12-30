#!/usr/bin/env python3
"""ARIC Visit 5 external validation of UK Biobank protein associations (Table S43)."""

import argparse

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from scipy.stats import spearmanr, t

# SomaScan Visit 5 log2 ANML assay identifiers, in matrix column notation.
ASSAYS = {
    "AKR1C4": "SeqId_18397_5", "ANGPTL3": "SeqId_10391_1",
    "CTSB": "SeqId_8007_19", "GALNT2": "SeqId_5764_4",
    "GSTA3": "SeqId_4993_16", "IL1RN": "SeqId_5353_89",
    "INHBB": "SeqId_13676_46", "INHBC": "SeqId_15686_49",
    "LCAT": "SeqId_15413_3", "NCAN": "SeqId_15573_110",
}
PCS = [f"PC{i}" for i in range(1, 11)]
EVENTS = {"dm", "kidney"}
OLS = {"hdl", "tg"}
RAW = {"ldl": "ldl_mg_dl", "hdl": "hdl_mg_dl", "tg": "tg_mg_dl", "dbp": "dbp_mm_hg"}


def standardize(x, ddof=1):
    sd = x.std(ddof=ddof)
    if not np.isfinite(sd) or sd <= 0:
        raise ValueError("Cannot standardize an empty or constant variable")
    return (x - x.mean()) / sd


def prepare(data, protein, trait):
    """Construct the trait-specific analysis set and the reference for protein capping."""
    assay = ASSAYS[protein]
    covars = ["male", "age", "smoking"]
    if trait in ("slope", "kidney"):
        covars.append("uacr")
    if trait == "kidney":
        covars.append("baseline_egfr")
    base = data.dropna(subset=[assay, *covars])

    if trait in RAW:
        base = base.dropna(subset=[RAW[trait]])
        y = base[RAW[trait]]
        if trait == "ldl":
            y = y / 38.67 / base.lipid_treatment.map({0: 1., 1: .7})
        elif trait == "dbp":
            y = y + 10 * base.bp_treatment.where(base.bp_treatment.isin([0, 1]))
        ref = base[assay]
        frame = base.assign(y=y).dropna(subset=["y", "race", "center"])
    elif trait == "slope":
        frame = base.assign(y=base.slope).dropna(subset=["y", "race", "center"])
        ref = frame[assay]
    else:
        base = base.dropna(subset=["race", "center"])
        if trait == "kidney":
            base = base.loc[base.kidney_eligible == 1]
        frame = base.assign(time=base[trait + "_time"], event=base[trait + "_event"])
        frame = frame.dropna(subset=["time", "event"])
        if (frame.time <= 0).any() or not frame.event.isin([0, 1]).all():
            raise ValueError(f"Invalid time or event indicator for {trait}")
        ref = base[assay] if trait == "kidney" else frame[assay]

    mid = ref.median()
    width = 5 * (ref - mid).abs().median()
    frame = frame.assign(capped=frame[assay].clip(mid - width, mid + width))
    if trait in OLS:
        frame["y"] = standardize(frame.y)
    if trait in RAW or trait == "dm":
        frame["protein"] = standardize(frame.capped, ddof=int(trait in OLS or trait == "dm"))
    return frame, covars


def design(frame, covars, trait, model, *, archived_smoking=False):
    x = frame[covars].copy()
    if not archived_smoking or trait in OLS:
        pos = x.columns.get_loc("smoking")
        smoking = x.pop("smoking")
        if not smoking.isin([0, 1, 2]).all():
            raise ValueError("Expected known smoking status in the analysis sample")
        x.insert(pos, "current", smoking.eq(2).astype(float))
        x.insert(pos + 1, "former", smoking.eq(1).astype(float))
    if model == "pc":
        x[PCS] = frame[PCS].apply(standardize)
    else:
        for col, ref in [("race", "W"), ("center", "F")]:
            levels = pd.get_dummies(frame[col], prefix=col, dtype=float)
            x = x.join(levels.drop(columns=[f"{col}_{ref}"]))

    # Kidney exposures are rescaled within each sample. The PC-adjusted
    # diabetes fit also uses the subset SD after capping in the full sample.
    if trait in ("kidney", "slope") or (trait == "dm" and model == "pc"):
        x["protein"] = standardize(frame.capped, ddof=int(trait != "slope"))
    else:
        x["protein"] = frame.protein
    return x


def fit_linear(x, y, penalty):
    X = np.column_stack([np.ones(len(x)), x.to_numpy(float)])
    n, k = X.shape
    if n <= k or np.linalg.matrix_rank(X) != k:
        raise ValueError("Insufficient observations or rank-deficient ARIC model")
    # The ridge term applies to the full cross-product matrix, including the intercept.
    A = np.linalg.solve(X.T @ X + penalty * np.eye(k), X.T)
    beta = A @ y
    se = np.linalg.norm(A[-1]) * np.linalg.norm(y - X @ beta) / np.sqrt(n - k)
    delta = t.ppf(.975, n - k) * se
    b = beta[-1]
    return b, se, b - delta, b + delta, 2 * t.sf(abs(b / se), n - k)


def fit_cox(x, frame, penalty):
    data = x.assign(time=frame.time, event=frame.event)
    model = CoxPHFitter(penalizer=penalty).fit(
        data, duration_col="time", event_col="event",
        fit_options={"step_size": .2, "precision": 1e-10, "max_steps": 400},
    )
    r = model.summary.loc["protein"]
    return r["coef"], r["se(coef)"], r["coef lower 95%"], r["coef upper 95%"], r["p"]


def visit5_smoking(raw):
    """Map ARIC CIGT52 codes to never 0, former 1, current 2, unknown missing."""
    raw = pd.to_numeric(raw, errors="raise")
    if not raw.dropna().isin([1, 2, 3, 4]).all():
        raise ValueError("Unexpected Visit 5 CIGT52 code")
    return raw.map({1: 2., 2: 1., 3: 0., 4: np.nan})


def validate(data, pairs, cox_penalty=0., *, archived_smoking=False):
    if "CIGT52" in data:
        smoking = visit5_smoking(data.CIGT52)
        if "smoking" in data and not np.allclose(
                data.smoking.to_numpy(dtype=float, na_value=np.nan),
                smoking.to_numpy(dtype=float, na_value=np.nan), rtol=0, atol=0, equal_nan=True):
            raise ValueError("CIGT52 and harmonized smoking disagree")
        data = data.assign(smoking=smoking)
    if "key" in data and (data.key.isna().any() or data.key.duplicated().any()):
        raise ValueError("Supply one ARIC record per participant")
    if not data.male.dropna().isin([0, 1]).all() or not data.smoking.dropna().isin([0, 1, 2]).all():
        raise ValueError("Check the coding of sex and smoking status")
    pairs = pairs[["protein", "trait", "ukb_effect"]]
    if pairs.empty or pairs.duplicated(["protein", "trait"]).any():
        raise ValueError("Supply one UKB estimate per protein and trait")
    if not pairs.trait.isin(set(RAW) | EVENTS | {"slope"}).all():
        raise ValueError("Unknown trait label")
    if not pairs.protein.isin(ASSAYS).all() or not np.isfinite(pairs.ukb_effect).all():
        raise ValueError("Check the assay map and UKB estimates")
    if any(p in data for p in PCS) and not all(p in data for p in PCS):
        raise ValueError("Provide all ten PCs or omit all PC columns")

    rows = []
    for protein, trait, ukb in pairs.itertuples(index=False, name=None):
        full, covars = prepare(data, protein, trait)
        samples = {"full": full}
        if all(p in data for p in PCS):
            subset = full.dropna(subset=PCS)
            samples.update(subset=subset, pc=subset)
        for model, frame in samples.items():
            x = design(frame, covars, trait, model, archived_smoking=archived_smoking)
            if trait in EVENTS:
                penalty = cox_penalty
                b, se, lo, hi, p = fit_cox(x, frame, penalty)
                events = int(frame.event.sum())
                sd = 1.
            else:
                penalty = 0. if trait in OLS else .01
                b, se, lo, hi, p = fit_linear(x, frame.y.to_numpy(float), penalty)
                events = None
                sd = 1. if trait in OLS else frame.y.std()
            if not np.isfinite([b, se, lo, hi, p, sd]).all() or sd <= 0:
                raise ValueError(f"Invalid estimate for {protein} {trait} {model}")
            same = b * ukb > 0
            rows.append(dict(
                protein=protein, trait=trait, model=model, n=len(frame), events=events,
                penalty=penalty, scale="log_hr" if trait in EVENTS else "beta",
                b=b, se=se, ci_low=lo, ci_high=hi, p=p, outcome_sd=sd,
                ukb_effect=ukb, aric_effect=b / sd, same_direction=same,
                replicated=same and p < .05,
            ))
    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("aric", help="Harmonized ARIC Visit 5 CSV")
    parser.add_argument("pairs", help="UKB comparison set CSV")
    parser.add_argument("output", help="Aggregate associations CSV")
    parser.add_argument("--cox-penalty", type=float, choices=[0., .01], default=0.)
    parser.add_argument("--archived-smoking", action="store_true",
                        help="Replay the earlier numeric smoking term for traits other than HDL-C and TG")
    parser.add_argument("--visits", help="Longitudinal eGFR measurements CSV")
    parser.add_argument("--hospital", help="Hospital diagnosis and procedure codes CSV")
    parser.add_argument("--kidney-rule", choices=["creatinine_both", "paired_if_available"],
                        help="40%% decline definition for longitudinal derivation (default creatinine_both)")
    args = parser.parse_args()
    if args.kidney_rule and not args.visits:
        parser.error("--kidney-rule requires longitudinal inputs. Prederived data cannot be relabeled.")
    if bool(args.visits) != bool(args.hospital):
        parser.error("Provide both --visits and --hospital to derive kidney endpoints")
    data = pd.read_csv(args.aric, dtype={"key": str})
    if args.visits:
        from kidney import derive_kidney
        visits = pd.read_csv(args.visits, dtype={"key": str})
        codes = pd.read_csv(args.hospital, dtype={"key": str, "code": str})
        data = derive_kidney(data, visits, codes, args.kidney_rule or "creatinine_both")
    results = validate(data, pd.read_csv(args.pairs), args.cox_penalty,
                       archived_smoking=args.archived_smoking)
    results.to_csv(args.output, index=False)
    for model, rows in results.groupby("model", sort=False):
        print(model, "pairs", len(rows), "same direction", rows.same_direction.sum(),
              "replicated", rows.replicated.sum())
        if model == "full" and len(rows) > 1:
            print("Spearman rho", spearmanr(rows.ukb_effect, rows.aric_effect).statistic)


if __name__ == "__main__":
    main()
