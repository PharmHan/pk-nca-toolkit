"""Simulated data from a one-compartment model with first-order absorption."""
import numpy as np
import pandas as pd

TIMES = [0, 0.25, 0.5, 1, 1.5, 2, 3, 4, 6, 8, 12, 24, 36, 48, 72]


def one_compartment_oral(t, dose_mg, ka, ke, v_l, f=1.0):
    """Concentration (ng/mL) at time t (h). Dose in mg, V in L."""
    t = np.asarray(t, dtype=float)
    c = f * dose_mg * ka / (v_l * (ka - ke)) * (np.exp(-ke * t) - np.exp(-ka * t))
    return c * 1000.0  # mg/L -> ng/mL


def analytic_auc_inf(dose_mg, ke, v_l, f=1.0):
    """AUC0-inf (h*ng/mL) = F*Dose/CL."""
    return f * dose_mg / (v_l * ke) * 1000.0


def simulate_study(seed=2026, doses=(25, 50, 100, 200), n_per_dose=8,
                   fe_dose=100, cv_resid=0.10, lloq=0.5):
    """Simulate a single-ascending-dose study plus a 2-period food-effect cohort.

    Returns a long-format DataFrame: SUBJECT, COHORT, PERIOD, TREATMENT, DOSE, TIME, CONC.
    Concentrations below LLOQ are reported as the string 'BLQ'.
    """
    rng = np.random.default_rng(seed)
    rows = []
    sid = 100

    def profile(dose, ka, ke, v):
        c = one_compartment_oral(TIMES, dose, ka, ke, v)
        c = c * np.exp(rng.normal(0, cv_resid, len(TIMES)))
        c[0] = 0.0
        return c

    def iiv():
        return (1.2 * np.exp(rng.normal(0, 0.3)), 0.08 * np.exp(rng.normal(0, 0.25)),
                40 * np.exp(rng.normal(0, 0.2)))

    for d in doses:
        for _ in range(n_per_dose):
            sid += 1
            ka, ke, v = iiv()
            for t, c in zip(TIMES, profile(d, ka, ke, v)):
                rows.append((f"S{sid:03d}", f"SAD-{d}mg", 1, "Fasted", d, t, c))
    for i in range(n_per_dose):
        sid += 1
        ka, ke, v = iiv()
        seq = [("Fasted", 1.0, 1.0), ("Fed", 0.5, 1.15)]
        if i % 2:
            seq = seq[::-1]  # two sequences: Fasted->Fed and Fed->Fasted
        for per, (trt, ka_mult, f_mult) in enumerate(seq, start=1):
            c = profile(fe_dose, ka * ka_mult, ke, v / f_mult)
            for t, cc in zip(TIMES, c):
                rows.append((f"S{sid:03d}", "FE", per, trt, fe_dose, t, cc))
    df = pd.DataFrame(rows, columns=["SUBJECT", "COHORT", "PERIOD", "TREATMENT", "DOSE", "TIME", "CONC"])
    df["CONC"] = [("BLQ" if (c < lloq and t > 0) else round(float(c), 3)) for c, t in zip(df.CONC, df.TIME)]
    return df
