"""Strict, observed steady-state dosing-interval PK cross-checks.

This helper does not establish steady state, validate collection timing against
a protocol, assess a dosing decision, or replace a validated NCA system.
"""
import math

_DOSE_TO_MG = {"g": 1000.0, "mg": 1.0, "ug": 0.001}
_CONC_TO_NG_ML = {"ng/mL": 1.0, "ug/L": 1.0, "ug/mL": 1000.0, "mg/L": 1000.0}


def _positive(value, name):
    try:
        value = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} must be finite and positive") from exc
    if not math.isfinite(value) or value <= 0:
        raise ValueError(f"{name} must be finite and positive")
    return value


def steady_state_profile(times_h, concentrations, *, tau_h, dose, dose_unit,
                         conc_unit, blq="error", max_gap_h=None):
    """Compute one observed dosing interval at externally established steady state.

    Times are actual hours since interval start, strictly increasing and exactly
    bounded by 0 and tau_h. The final sample must represent the end of the
    interval, before the next dose (or equivalent pre-dose value). Unsorted,
    duplicate, missing, off-boundary and nonfinite samples raise ValueError;
    no interpolation, extrapolation, or silent removal. Optional max_gap_h
    rejects adjacent gaps beyond a method-defined limit. It is the caller's
    responsibility to check missing planned samples and verify steady state.

    Dose is active drug mass *per interval*, already converted from formulation
    mass if needed. Explicit supported units: g, mg, ug; ng/mL, ug/L, ug/mL,
    mg/L. Concentration BLQ is rejected unless blq="zero" is explicitly chosen
    according to the applicable analysis plan. Missing values always fail.

    Returns AUCtau (h*ng/mL), Cavg, Cmax, Cmin (ng/mL), Tmax (h), and
    CLss/F (L/h, apparent clearance for extravascular dosing). Cmin is the
    minimum observed concentration, not necessarily the pre-dose trough.
    """
    tau = _positive(tau_h, "tau_h")
    d = _positive(dose, "dose")
    if dose_unit not in _DOSE_TO_MG or conc_unit not in _CONC_TO_NG_ML:
        raise ValueError("unsupported units; use an explicit documented unit")
    if blq not in ("error", "zero"):
        raise ValueError("blq must be 'error' or 'zero'")
    gap = None if max_gap_h is None else _positive(max_gap_h, "max_gap_h")
    raw_t, raw_c = list(times_h), list(concentrations)
    if len(raw_t) < 2 or len(raw_t) != len(raw_c):
        raise ValueError("at least two paired observations are required")
    t, c = [], []
    for time, value in zip(raw_t, raw_c):
        try:
            time = float(time)
            if isinstance(value, str) and value.strip().upper() == "BLQ":
                if blq != "zero":
                    raise ValueError("BLQ requires explicit handling")
                value = 0.0
            else:
                value = float(value)
        except (TypeError, ValueError) as exc:
            raise ValueError("invalid time or concentration; check missing or BLQ values") from exc
        value *= _CONC_TO_NG_ML[conc_unit]
        if not math.isfinite(time) or not math.isfinite(value) or value < 0:
            raise ValueError("times and concentrations must be finite; concentration cannot be negative")
        t.append(time)
        c.append(value)
    if t[0] != 0 or t[-1] != tau:
        raise ValueError("observations must cover exactly 0 through tau_h")
    widths = [end - start for start, end in zip(t, t[1:])]
    if any(dt <= 0 for dt in widths):
        raise ValueError("times must be strictly increasing without duplicates")
    if gap is not None and any(dt > gap for dt in widths):
        raise ValueError("observed interval gap exceeds max_gap_h")
    areas = []
    for dt, c1, c2 in zip(widths, c, c[1:]):
        if c2 >= c1 or c2 == 0:
            areas.append(dt * (c1 / 2 + c2 / 2))
        else:
            # Stable for nearly equal positive concentrations; fall back to
            # separate logarithms when the relative change is rounded to one.
            rel = (c1 - c2) / c1
            den = -math.log1p(-rel) if rel < 1 else math.log(c1) - math.log(c2)
            areas.append(dt * ((c1 - c2) / den))
    try:
        auc = math.fsum(areas)
    except OverflowError as exc:
        raise ValueError("AUCtau must be finite and positive") from exc
    if not math.isfinite(auc) or auc <= 0:
        raise ValueError("AUCtau must be finite and positive")
    cl = d * _DOSE_TO_MG[dose_unit] * 1000 / auc
    cavg = auc / tau
    if not math.isfinite(cl) or cl <= 0 or not math.isfinite(cavg) or cavg <= 0:
        raise ValueError("derived PK values are not representable")
    peak = max(c)
    return {"AUCtau": auc, "Cavg": cavg, "CLss/F": cl,
            "Cmax": peak, "Tmax": t[c.index(peak)], "Cmin": min(c)}
