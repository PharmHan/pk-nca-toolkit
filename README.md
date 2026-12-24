# pk-nca-toolkit

A small, transparent Python toolkit for clinical pharmacokinetic (PK) **non-compartmental analysis (NCA)** that follows Phoenix WinNonlin default conventions, plus dose-proportionality and food-effect statistics and standard concentration-time plots.

> All data in this repository are **simulated** from a seeded one-compartment oral model. No real study data are included.

## Features

| Area | What is computed |
|---|---|
| NCA | C<sub>max</sub>, t<sub>max</sub> (first occurrence), C<sub>last</sub>, t<sub>last</sub>, AUC<sub>0-t</sub> (linear-up / log-down), λ<sub>z</sub>, t<sub>1/2</sub>, AUC<sub>0-∞</sub>, %AUC<sub>extrap</sub>, CL/F, V<sub>z</sub>/F |
| λ<sub>z</sub> selection | Last *n* ≥ 3 post-t<sub>max</sub> points with C &gt; 0, fit ln(C) vs t, negative slope required, highest adjusted R² wins (n capped at 6 for single dose; uncapped option for multiple dose) |
| Acceptance | Terminal parameters flagged `terminal_accepted = False` if adjusted R² &lt; 0.90 or %AUC<sub>extrap</sub> &gt; 20% (kept in listings, excluded from summaries) |
| Descriptive stats | n, arithmetic mean, SD, CV%, median, min, max, geometric mean, geometric CV% |
| Dose linearity | Power model ln(PK) = α + β·ln(Dose), 90% CI of β vs. criterion (1 + ln 0.8 / ln r, 1 + ln 1.25 / ln r), r = Dose<sub>max</sub>/Dose<sub>min</sub> |
| Food effect | ANOVA on ln scale (subject + period + treatment), GMR (Fed/Fasted) with 90% CI, geometric LS means, intra-subject CV%, 80.00–125.00% check |
| Plots | Mean (±SD) linear and semi-log, individual semi-log, ln–ln power-model scatter |

## Conventions

- BLQ → 0; blank values remain missing; all-zero/all-missing profiles are excluded.
- Linear trapezoid when concentrations rise (or either is 0), log trapezoid when they fall:
  ΔAUC = (C<sub>1</sub> − C<sub>2</sub>) / ln(C<sub>1</sub>/C<sub>2</sub>) × (t<sub>2</sub> − t<sub>1</sub>).
- t<sub>1/2</sub> = ln 2 / λ<sub>z</sub>; AUC<sub>0-∞</sub> = AUC<sub>0-t</sub> + C<sub>last</sub>/λ<sub>z</sub>.
- CL/F (L/h) = Dose (mg) × 1000 / AUC<sub>0-∞</sub> (h·ng/mL); V<sub>z</sub>/F (L) = (CL/F)/λ<sub>z</sub>.
- Geometric CV% = 100 × √(exp(s²) − 1), s = SD of ln-transformed values.

## Installation

```bash
pip install -r requirements.txt
```

## Usage

```python
import pandas as pd
from pknca import run_nca, power_model, food_effect
from pknca.stats import summarize

df = pd.read_csv("examples/simulated_concentrations.csv", dtype={"CONC": str})
nca = run_nca(df)                     # one row per subject/period
table = summarize(nca, by="COHORT")   # descriptive statistics
```

Input columns: `SUBJECT, COHORT, PERIOD, TREATMENT, DOSE (mg), TIME (h), CONC (ng/mL or "BLQ")`.

Run the full example (writes to `examples/output/`):

```bash
python examples/run_example.py
```

| Output | Content |
|---|---|
| `nca_individual.csv` | Individual NCA parameters |
| `nca_summary_by_cohort.csv` | Descriptive statistics by dose cohort |
| `dose_linearity.csv`, `power_*.png` | Power-model results and ln–ln plots |
| `food_effect.csv` | GMR and 90% CI for C<sub>max</sub>, AUC<sub>0-t</sub>, AUC<sub>0-∞</sub> |
| `mean_linear.png`, `mean_semilog.png`, `fe_mean_semilog.png`, `individual_semilog.png` | Concentration-time plots |

## Tests

```bash
pytest -q
```

Tests check the AUC algorithm against analytic results (exact for a mono-exponential decline; AUC<sub>0-∞</sub>, λ<sub>z</sub>, CL/F and V<sub>z</sub>/F against the one-compartment closed form F·Dose/CL), geometric statistics, power-model criteria and food-effect GMR recovery.


## Observed steady-state dosing interval cross-check

Use only when steady state is established independently and the actual sampling
times and dose are verified. Provide one interval per participant/profile, with
actual hours after the interval start (0) through the observed end (tau, before
the next dose). The helper rejects unpaired, missing, unsorted, duplicate,
nonfinite and off-boundary observations; it does not interpolate boundaries,
extrapolate, impute concentrations or infer steady state. Check planned sample
coverage against the study's analysis plan separately; an optional method-defined
maximum adjacent time gap can be supplied as max_gap_h. BLQ is an error unless
explicitly set to zero according to the analysis plan (blq="zero").

Dose is the active drug mass per interval, not total daily dose for a multiple-dose
daily regimen or product mass. Supported explicit dose units: g, mg, ug (microgram);
concentration units: ng/mL, ug/L, ug/mL, mg/L. Output AUCtau is h*ng/mL, Cavg,
Cmax and observed Cmin are ng/mL, Tmax is hours, and apparent CLss/F is L/h.
The calculation uses linear-up/log-down integration, Cavg = AUCtau/tau,
CLss/F = dose_mg * 1000 / AUCtau for extravascular dosing. Do not substitute
nominal timestamps for actual observations without an applicable documented rule.

Fictitious constant profile (not a study result):

    from pknca import steady_state_profile
    result = steady_state_profile(
        [0, 2, 4], [100, 100, 100], tau_h=4,
        dose=2, dose_unit="mg", conc_unit="ng/mL",
        max_gap_h=2,
    )
    # AUCtau=400 h*ng/mL; Cavg=100 ng/mL; CLss/F=5 L/h

Calculate each eligible individual separately, then summarize the resulting
parameters using the existing describe helper. Do not compute clearance
from the mean concentration profile or mean AUC; it is a nonlinear ratio.
This helper is for independent numerical QC only, is not clinically validated,
and does not recommend or adjust doses.

## Public data safety

The checked-in examples are synthetic. Keep actual study inputs, exports and
results outside this repository; inspect every staged file before committing.
Ignore rules reduce accidental additions, but do not protect tracked files or
guarantee confidentiality. Do not force-add clinical files or credentials.

## Disclaimer

For education and independent cross-checking. It is not a validated system; regulatory analyses should use validated software and a prespecified SAP.

## License

MIT © 2026 Hanlin Song
