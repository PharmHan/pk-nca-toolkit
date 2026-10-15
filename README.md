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

## Disclaimer

For education and independent cross-checking. It is not a validated system; regulatory analyses should use validated software and a prespecified SAP.

## License

MIT © 2026 Hanlin Song
