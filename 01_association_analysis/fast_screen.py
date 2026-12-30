"""Blockwise ridge and unpenalized Efron Cox screens on one risk set."""
import ctypes
from functools import lru_cache
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from scipy.stats import norm, t, false_discovery_control
from lifelines import CoxPHFitter


@lru_cache(maxsize=1)
def _solver():
    with TemporaryDirectory() as tmp:
        binary = str(Path(tmp) / "cox.so")
        subprocess.run(["c++", "-std=c++17", "-O3", "-shared", "-fPIC", "-pthread",
                        str(Path(__file__).with_name("cox.cpp")), "-o", binary], check=True)
        solve = ctypes.CDLL(binary).cox
        solve.argtypes = [ctypes.c_int]*4 + [ctypes.c_void_p]*5 + [ctypes.c_double, ctypes.c_void_p]
        solve.restype = None
        return solve


def _z(x, ddof):
    sd = x.std(axis=-1, ddof=ddof, keepdims=True)
    if not np.isfinite(sd).all() or (sd <= 0).any():
        raise ValueError("Check for constant or missing columns")
    return (x - x.mean(axis=-1, keepdims=True)) / sd


def _ridge(z, y, x, standardized):
    # Schur complement of the common covariate block, with a penalized intercept.
    if standardized:
        z = z.copy()
        z[:, 1:12] = _z(z[:, 1:12].T, 1).T
        y = _z(y, 1)
    b = np.column_stack([np.ones(len(y)), z])
    df = len(y) - b.shape[1] - 1
    penalty = 0.01
    h = np.linalg.inv(b.T @ b + penalty*np.eye(b.shape[1]))
    cy, xy, cx = b.T @ y, x @ y, b.T @ x.T
    proj = h @ cx
    denom = len(y) - int(standardized) + penalty - (cx * proj).sum(axis=0)
    beta = (xy - cx.T @ (h @ cy)) / denom
    a = (h @ cy)[:, None] - proj * beta
    rss = y @ y - cy @ a - xy * beta - penalty*((a*a).sum(axis=0) + beta**2)
    var = 1/denom - penalty*(1 + (proj*proj).sum(axis=0))/denom**2
    return beta, np.sqrt(var * rss / df), df


def _cox(frame, covariates, z):
    days = np.ascontiguousarray(frame.days, dtype=np.int32)
    event = np.ascontiguousarray(frame.event, dtype=np.int32)
    if np.any(days != frame.days) or np.any(days <= 0) or not np.isin(frame.event, [0, 1]).all():
        raise ValueError("Expected positive integer days and binary events")
    z = np.ascontiguousarray(_z(z.T, 1).T)
    design = pd.DataFrame(z, columns=covariates).assign(days=days, event=event)
    opts = dict(precision=1e-10, r_precision=1e-13, max_steps=300)
    model = CoxPHFitter().fit(design, "days", "event", batch_mode=True,
                              fit_options=dict(opts, step_size=0.08 if abs(z).max() > 25 else 0.9))
    init = np.ascontiguousarray(model.params_.loc[covariates].values)
    solve = _solver()

    def batch(x):
        x = np.ascontiguousarray(x)
        result = np.zeros((len(x), 3))
        solve(len(z), z.shape[1], len(x), 3, days.ctypes.data, event.ctypes.data,
              z.ctypes.data, x.ctypes.data, init.ctypes.data, 0., result.ctypes.data)
        for i in np.flatnonzero((result[:, 2] <= 0) | ~np.isfinite(result).all(axis=1)):
            ref = CoxPHFitter().fit(design.assign(marker=x[i]), "days", "event", batch_mode=True,
                                    initial_point=np.r_[init, 0.], fit_options=opts)
            result[i, :2] = ref.summary.loc["marker", ["coef", "se(coef)"]]
        return result[:, 0], result[:, 1]
    return batch


def fit(frame, features, covariates, outcome, kind, standardized=False, normal_ci=False):
    cox = kind == "cox"
    if cox and not frame.days.is_monotonic_decreasing:
        frame = frame.sort_values("days", ascending=False)
    z = frame[covariates].to_numpy(float)
    if cox:
        batch = _cox(frame, covariates, z)
    else:
        y = frame[outcome].to_numpy(float)
    results = []
    block = max(1, min(80, 4000000 // len(frame)))
    for start in range(0, len(features), block):
        names = features[start:start + block]
        x = np.stack([frame[k].to_numpy(float) for k in names])
        good = np.isfinite(x).all(axis=1)
        if np.any(np.isfinite(x).sum(axis=1) < 100):
            raise ValueError("Each marker needs at least 100 complete observations")
        if cox and not good.all():
            raise ValueError("Impute Cox markers before running the screen")
        groups = [np.where(good)[0]] if good.any() else []
        for idx in groups + [np.array([i]) for i in np.where(~good)[0]]:
            rows = slice(None) if good[idx[0]] else np.isfinite(x[idx[0]])
            w = _z(x[idx][:, rows], int(cox or standardized))
            if cox:
                b, se = batch(w)
                p = 2 * norm.sf(abs(b/se))
                crit = norm.ppf(.975)
            else:
                b, se, df = _ridge(z[rows], y[rows], w, standardized)
                p = 2 * t.sf(abs(b/se), df)
                crit = 1.96 if normal_ci else t.ppf(.975, df)
            lo, hi = b - crit*se, b + crit*se
            res = pd.DataFrame(dict(feature=np.array(names)[idx], n=w.shape[1], beta=b, se=se, p=p,
                                    ci_lo=np.exp(lo) if cox else lo, ci_hi=np.exp(hi) if cox else hi))
            if cox:
                res["hr"] = np.exp(b)
                res["events"] = int(frame.event.sum())
            results.append(res)
    result = pd.concat(results).set_index("feature").loc[features].reset_index()
    if not np.isfinite(result[["beta", "se", "p"]]).all().all() or result.se.min() <= 0:
        raise ValueError("Invalid estimate")
    result["q"] = false_discovery_control(result.p)
    return result
