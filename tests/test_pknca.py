import math
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pknca import auc_lin_up_log_down, nca_profile, power_model, food_effect, geomean, geocv, simulate_study, run_nca
from pknca.simulate import one_compartment_oral, analytic_auc_inf


def test_log_trapezoid_exact_for_monoexponential():
    t = np.array([0, 2, 5, 9, 15.0]); c = 100 * np.exp(-0.2 * t)
    assert auc_lin_up_log_down(t, c) == pytest.approx(100 / 0.2 * (1 - math.exp(-3)), rel=1e-12)


def test_linear_up():
    assert auc_lin_up_log_down([0, 1, 2], [0, 10, 20]) == pytest.approx(20.0)


def test_auc_inf_vs_analytic_one_compartment():
    dose, ka, ke, v = 100, 1.5, 0.1, 50
    t = np.concatenate([np.linspace(0, 4, 81), np.linspace(4.25, 96, 368)])
    r = nca_profile(t, one_compartment_oral(t, dose, ka, ke, v), dose_mg=dose)
    assert r["AUC0-inf"] == pytest.approx(analytic_auc_inf(dose, ke, v), rel=1e-3)
    assert r["lambda_z"] == pytest.approx(ke, rel=1e-4)
    assert r["t1/2"] == pytest.approx(math.log(2) / ke, rel=1e-4)
    assert r["CL/F"] == pytest.approx(v * ke, rel=1e-3)
    assert r["Vz/F"] == pytest.approx(v, rel=1e-3)
    assert r["terminal_accepted"]


def test_cmax_tmax_first_occurrence_and_blq():
    r = nca_profile([0, 1, 2, 4, 8, 12], ["BLQ", 5, 10, 10, 4, 1.6])
    assert r["Cmax"] == 10 and r["Tmax"] == 2


def test_extrapolation_percent():
    r = nca_profile([0, 1, 2, 4, 8, 12], [0, 5, 10, 8, 4, 2])
    assert r["AUC%extrap"] == pytest.approx(100 * (r["AUC0-inf"] - r["AUC0-t"]) / r["AUC0-inf"])


def test_geometric_stats():
    assert geomean([1, 10, 100]) == pytest.approx(10)
    s2 = np.var(np.log([2, 4, 8]), ddof=1)
    assert geocv([2, 4, 8]) == pytest.approx(100 * math.sqrt(math.exp(s2) - 1))


def test_power_model_perfect_proportionality():
    d = np.repeat([10, 20, 40, 80], 3)
    pk = 5 * d * np.tile([0.98, 1.0, 1.02], 4)
    r = power_model(d, pk)
    assert r["beta"] == pytest.approx(1.0, abs=1e-9)
    assert r["conclusion"] == "Dose proportional"
    assert r["crit_lower"] == pytest.approx(1 + math.log(0.8) / math.log(8))


def test_food_effect_known_ratio():
    rng = np.random.default_rng(1)
    rows = []
    for i in range(12):
        base = 100 * math.exp(rng.normal(0, 0.3)); e = rng.normal(0, 0.05, 2)
        pf, pd_ = (1, 2) if i % 2 == 0 else (2, 1)  # balanced 2x2 crossover
        rows += [dict(SUBJECT=i, PERIOD=pf, TREATMENT="Fasted", Cmax=base * math.exp(e[0])),
                 dict(SUBJECT=i, PERIOD=pd_, TREATMENT="Fed", Cmax=1.25 * base * math.exp(e[1]))]
    r = food_effect(pd.DataFrame(rows), "Cmax")
    assert r["GMR_pct"] == pytest.approx(125, rel=0.06)
    assert r["CI90_lower"] < r["GMR_pct"] < r["CI90_upper"]
    assert r["N"] == 12


def test_simulated_study_reproducible():
    a, b = simulate_study(seed=7), simulate_study(seed=7)
    pd.testing.assert_frame_equal(a, b)
    nca = run_nca(a)
    assert len(nca) == 4 * 8 + 2 * 8
