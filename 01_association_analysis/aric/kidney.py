"""Derive ARIC slope and kidney events from harmonized visits and hospital codes."""

import re
from collections import defaultdict

import numpy as np
import pandas as pd


def classify(code):
    raw = str(code).strip().upper()
    c = raw.replace(".", "")
    if c in {"N186", "5856", "N180", "N185", "5855", "Z992", "V451", "V4511", "V4512",
             "Z940", "V420", "Z4822", "99681"}:
        return "direct"
    if c.startswith("T861") or raw in ("55.61", "55.69") or re.fullmatch(r"0TY[01]0(?:Z[012])?", c):
        return "direct"
    if raw in ("39.95", "54.98") or re.fullmatch(r"5A1D[06789](?:[0-9A-Z]{2})?", c):
        return "procedure"
    if c.startswith("N17") or re.fullmatch(r"584(?:\.|\.?[5-9])?", raw):
        return "aki"
    return None


def repeated(days):
    dates = sorted(days)
    return next((d for d in dates[1:] if d - dates[0] >= 90), None)


RULES = ("creatinine_both", "paired_if_available")


def decline_40(baseline, follow, rule):
    """Use one equation per pair. The recorded eGFR fields have two decimals."""
    if rule not in RULES:
        raise ValueError("Unknown kidney event rule")
    if rule == "paired_if_available" and pd.notna(baseline.egfr_cc) and pd.notna(follow.egfr_cc):
        base, last = baseline.egfr_cc, follow.egfr_cc
    else:
        base, last = baseline.egfr_cr, follow.egfr_cr
    if not np.isfinite([base, last]).all() or min(base, last) <= 0:
        raise ValueError("Incomplete pair. Review missing eGFR before modelling.")
    return 100 * round(100 * last) <= 60 * round(100 * base)


def outcomes(row, visits, hospital, rule="creatinine_both"):
    result = dict(slope=np.nan, baseline_egfr=np.nan, kidney_eligible=0,
                  kidney_event=np.nan, kidney_time=np.nan)
    draw = row.draw_day
    baseline = next((v for v in visits if v.visit == 5), None)
    if baseline is None or pd.isna(draw):
        return result
    result["baseline_egfr"] = baseline.egfr
    follow = [v for v in visits if v.visit in (6, 7)]
    # Use the last eligible visit and the same equation at both ends of the slope.
    candidates = [v for v in follow if v.day > draw and v.day - baseline.day >= 3 * 365.25
                  and (pd.isna(row.slope_death_day) or v.day <= row.slope_death_day)]
    if candidates:
        last = max(candidates, key=lambda v: (v.day, v.visit))
        use_both = pd.notna(baseline.egfr_cc) and pd.notna(last.egfr_cc)
        change = last.egfr_cc - baseline.egfr_cc if use_both else last.egfr_cr - baseline.egfr_cr
        result["slope"] = change * 365.25 / (last.day - baseline.day)

    direct = [day for day, tags in hospital.items() if "direct" in tags]
    dialysis = [day for day, tags in hospital.items() if "procedure" in tags and "aki" not in tags]
    if (any(v.visit <= 5 and v.egfr < 15 for v in visits)
            or any(day <= draw for day in direct)
            or repeated(day for day in dialysis if day <= draw) is not None):
        return result
    result["kidney_eligible"] = 1

    start = draw + 30
    death = row.event_death_day
    if any(day <= start for day in direct) or (pd.notna(death) and death <= start):
        return result

    # Hospital ascertainment and clinic measurements have separate follow-up limits.
    end = row.hospital_end_day
    if pd.notna(death) and pd.notna(end):
        end = min(end, death)
    if pd.isna(end) or end <= start:
        end = draw
    hits = [day for day in direct if start < day <= end]
    second = repeated(day for day in dialysis if start < day <= end)
    if second is not None:
        hits.append(second)
    for v in follow:
        if v.day <= max(draw, baseline.day) + 30 or (pd.notna(death) and v.day > death):
            continue
        end = max(end, v.day)
        if decline_40(baseline, v, rule):
            hits.append(v.day)
    if end > start:
        result["kidney_event"] = int(bool(hits))
        result["kidney_time"] = (min(hits, default=end) - draw) / 365.25
    return result


def derive_kidney(aric, visits, codes, rule="creatinine_both"):
    if rule not in RULES:
        raise ValueError("Unknown kidney event rule")
    if aric.key.duplicated().any() or aric.key.isna().any() or visits.duplicated(["key", "visit"]).any():
        raise ValueError("Check unique participant and visit keys")
    labs = visits.dropna(subset=["day"]).copy()
    for name in ("egfr_cc", "egfr_cr"):
        labs[name] = labs[name].where(labs[name] > 0)
    labs["egfr"] = labs.egfr_cc.fillna(labs.egfr_cr)
    by_person = defaultdict(list)
    for v in labs.dropna(subset=["egfr"]).itertuples(index=False):
        by_person[v.key].append(v)
    records = defaultdict(lambda: defaultdict(set))
    tags = {code: classify(code) for code in codes.code.dropna().unique()}
    for r in codes.dropna(subset=["code", "day"]).itertuples(index=False):
        if tags[r.code]:
            records[r.key][r.day].add(tags[r.code])
    rows = [outcomes(r, by_person[r.key], records[r.key], rule) for r in aric.itertuples(index=False)]
    return aric.join(pd.DataFrame(rows, index=aric.index))
