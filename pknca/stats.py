"""Descriptive statistics in WinNonlin / TFL style."""
import numpy as np
import pandas as pd


def geomean(x):
    x = np.asarray(x, float); x = x[~np.isnan(x)]
    return float(np.exp(np.mean(np.log(x)))) if len(x) and np.all(x > 0) else np.nan


def geocv(x):
    """Geometric CV% = 100*sqrt(exp(s^2)-1), s = SD of ln(x)."""
    x = np.asarray(x, float); x = x[~np.isnan(x)]
    if len(x) < 2 or np.any(x <= 0):
        return np.nan
    return float(100 * np.sqrt(np.exp(np.var(np.log(x), ddof=1)) - 1))


def describe(x):
    x = np.asarray(x, float); x = x[~np.isnan(x)]
    n = len(x)
    if n == 0:
        return dict(n=0)
    mean = float(x.mean()); sd = float(x.std(ddof=1)) if n > 1 else np.nan
    return dict(n=n, mean=mean, sd=sd, cv_pct=100 * sd / mean if n > 1 and mean else np.nan,
                median=float(np.median(x)), min=float(x.min()), max=float(x.max()),
                geomean=geomean(x), geocv_pct=geocv(x))


TERMINAL = ["lambda_z", "t1/2", "AUC0-inf", "AUC%extrap", "CL/F", "Vz/F"]


def summarize(nca, by="COHORT", params=("Cmax", "Tmax", "AUC0-t", "AUC0-inf", "t1/2", "CL/F", "Vz/F")):
    """Descriptive table; terminal parameters use terminal-accepted subjects only."""
    rows = []
    for grp, g in nca.groupby(by, sort=False):
        for p in params:
            vals = g.loc[g["terminal_accepted"], p] if p in TERMINAL else g[p]
            rows.append({by: grp, "Parameter": p, **describe(vals.values)})
    return pd.DataFrame(rows)
