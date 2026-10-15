"""Core NCA, following Phoenix WinNonlin defaults (linear-up / log-down)."""
import math
import numpy as np
import pandas as pd


def clean_conc(values):
    """BLQ -> 0; blank stays NaN."""
    out = []
    for v in values:
        if isinstance(v, str):
            s = v.strip().upper()
            out.append(0.0 if s == "BLQ" else (np.nan if s == "" else float(s)))
        else:
            out.append(float(v) if v is not None else np.nan)
    return np.array(out, dtype=float)


def auc_lin_up_log_down(t, c):
    """AUC from first to last point with the linear-up / log-down rule."""
    t = np.asarray(t, float); c = np.asarray(c, float)
    auc = 0.0
    for i in range(len(t) - 1):
        t1, t2, c1, c2 = t[i], t[i + 1], c[i], c[i + 1]
        dt = t2 - t1
        if c2 >= c1 or c1 <= 0 or c2 <= 0:
            auc += (c1 + c2) / 2 * dt
        else:
            auc += (c1 - c2) / math.log(c1 / c2) * dt
    return auc


def select_lambda_z(t, c, tmax, max_points=6):
    """Best-fit lambda_z: last n points (n >= 3) after Tmax, highest adjusted R^2.

    max_points=6 for single dose; pass None for uncapped (multiple-dose convention).
    Returns dict or None.
    """
    t = np.asarray(t, float); c = np.asarray(c, float)
    m = (t > tmax) & (c > 0)
    tt, cc = t[m], c[m]
    nmax = len(tt) if max_points is None else min(max_points, len(tt))
    best = None
    for n in range(3, nmax + 1):
        x, y = tt[-n:], np.log(cc[-n:])
        slope, icpt = np.polyfit(x, y, 1)
        if slope >= 0:
            continue
        pred = icpt + slope * x
        ss_res = float(np.sum((y - pred) ** 2)); ss_tot = float(np.sum((y - y.mean()) ** 2))
        r2 = 1 - ss_res / ss_tot if ss_tot > 0 else 1.0
        adj = 1 - (1 - r2) * (n - 1) / (n - 2)
        if best is None or adj > best["adj_r2"] + 1e-4:
            best = dict(lambda_z=-slope, adj_r2=adj, r2=r2, n_lambda_z=n,
                        lz_start=float(x[0]), lz_end=float(x[-1]))
    return best


def nca_profile(t, c, dose_mg=None, max_points=6, adj_r2_min=0.9, extrap_max=20.0):
    """NCA for one extravascular single-dose profile. Units: h, ng/mL, mg."""
    t = np.asarray(t, float); c = clean_conc(c)
    ok = ~np.isnan(c); t, c = t[ok], c[ok]
    order = np.argsort(t); t, c = t[order], c[order]
    res = {}
    imax = int(np.argmax(c))
    res["Cmax"], res["Tmax"] = float(c[imax]), float(t[imax])
    pos = np.where(c > 0)[0]
    ilast = int(pos[-1])
    res["Tlast"], res["Clast"] = float(t[ilast]), float(c[ilast])
    res["AUC0-t"] = auc_lin_up_log_down(t[: ilast + 1], c[: ilast + 1])
    lz = select_lambda_z(t[: ilast + 1], c[: ilast + 1], res["Tmax"], max_points)
    for k in ["lambda_z", "adj_r2", "n_lambda_z", "t1/2", "AUC0-inf", "AUC%extrap", "CL/F", "Vz/F"]:
        res[k] = np.nan
    if lz:
        res.update(lambda_z=lz["lambda_z"], adj_r2=lz["adj_r2"], n_lambda_z=lz["n_lambda_z"])
        res["t1/2"] = math.log(2) / lz["lambda_z"]
        res["AUC0-inf"] = res["AUC0-t"] + res["Clast"] / lz["lambda_z"]
        res["AUC%extrap"] = 100 * (res["AUC0-inf"] - res["AUC0-t"]) / res["AUC0-inf"]
        if dose_mg:
            res["CL/F"] = dose_mg * 1000 / res["AUC0-inf"]
            res["Vz/F"] = res["CL/F"] / lz["lambda_z"]
    res["terminal_accepted"] = bool(lz) and res["adj_r2"] >= adj_r2_min and res["AUC%extrap"] <= extrap_max
    return res


def run_nca(df, id_cols=("SUBJECT", "COHORT", "PERIOD", "TREATMENT", "DOSE"), **kw):
    """Run NCA on a long DataFrame with TIME and CONC columns."""
    out = []
    for key, g in df.groupby(list(id_cols), sort=False):
        conc = clean_conc(g["CONC"])
        if np.all(np.isnan(conc) | (conc == 0)):
            continue  # all-missing / all-BLQ profile excluded
        r = nca_profile(g["TIME"].values, g["CONC"].values, dose_mg=g["DOSE"].iloc[0], **kw)
        out.append({**dict(zip(id_cols, key)), **r})
    return pd.DataFrame(out)
