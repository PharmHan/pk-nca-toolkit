"""Dose proportionality by the power model ln(PK) = a + b*ln(Dose)."""
import math
import numpy as np
from scipy import stats


def power_model(dose, pk, level=0.90):
    dose = np.asarray(dose, float); pk = np.asarray(pk, float)
    m = ~np.isnan(pk) & (pk > 0); dose, pk = dose[m], pk[m]
    x, y = np.log(dose), np.log(pk)
    n = len(x)
    b, a = np.polyfit(x, y, 1)
    resid = y - (a + b * x)
    s2 = float(resid @ resid) / (n - 2)
    se_b = math.sqrt(s2 / float(((x - x.mean()) ** 2).sum()))
    tq = stats.t.ppf(0.5 + level / 2, n - 2)
    lo, hi = b - tq * se_b, b + tq * se_b
    r = dose.max() / dose.min()
    crit = (1 + math.log(0.8) / math.log(r), 1 + math.log(1.25) / math.log(r))
    if crit[0] <= lo and hi <= crit[1]:
        verdict = "Dose proportional"
    elif hi < crit[0] or lo > crit[1]:
        verdict = "Not dose proportional"
    else:
        verdict = "Inconclusive"
    return dict(N=n, alpha=a, beta=b, se_beta=se_b, ci_lower=lo, ci_upper=hi,
                crit_lower=crit[0], crit_upper=crit[1], conclusion=verdict)
