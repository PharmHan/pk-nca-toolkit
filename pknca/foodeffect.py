"""Food-effect / bioequivalence: GMR and 90% CI on the log scale.

Fits the ANOVA model ln(PK) ~ subject + period + treatment by least squares
(fixed-effects equivalent of the standard 2x2 crossover mixed model with
complete data). Intra-subject CV% = 100*sqrt(exp(MSE)-1).
"""
import math
import numpy as np
import pandas as pd
from scipy import stats


def food_effect(df, param, test="Fed", ref="Fasted", level=0.90,
                subject="SUBJECT", period="PERIOD", treatment="TREATMENT"):
    d = df[[subject, period, treatment, param]].dropna()
    d = d[d[param] > 0]
    both = d.groupby(subject)[treatment].nunique()
    d = d[d[subject].isin(both[both == 2].index)]
    y = np.log(d[param].values)
    X = pd.get_dummies(d[[subject]].astype(str), drop_first=False).astype(float)
    X["period"] = (d[period].values != d[period].min()).astype(float)
    X["trt"] = (d[treatment].values == test).astype(float)
    X = X.values
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    dfe = len(y) - np.linalg.matrix_rank(X)
    mse = float(resid @ resid) / dfe
    cov = mse * np.linalg.pinv(X.T @ X)
    est, se = beta[-1], math.sqrt(cov[-1, -1])
    tq = stats.t.ppf(0.5 + level / 2, dfe)
    n = d[subject].nunique()
    lsm_t = math.exp(np.mean(np.log(d.loc[d[treatment] == test, param])))
    lsm_r = math.exp(np.mean(np.log(d.loc[d[treatment] == ref, param])))
    lo, hi = 100 * math.exp(est - tq * se), 100 * math.exp(est + tq * se)
    return dict(Parameter=param, N=n, GeoLSM_test=lsm_t, GeoLSM_ref=lsm_r,
                GMR_pct=100 * math.exp(est), CI90_lower=lo, CI90_upper=hi,
                intra_CV_pct=100 * math.sqrt(math.exp(mse) - 1),
                within_80_125=bool(lo >= 80 and hi <= 125))
