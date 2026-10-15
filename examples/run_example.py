"""End-to-end example: simulate -> NCA -> summaries -> dose linearity -> food effect -> plots."""
from pathlib import Path
import sys
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from pknca import simulate_study, run_nca, power_model, food_effect
from pknca.stats import summarize
from pknca import plots

OUT = HERE / "output"; OUT.mkdir(exist_ok=True)
src = HERE / "simulated_concentrations.csv"
if not src.exists():
    simulate_study(seed=2026).to_csv(src, index=False)
df = pd.read_csv(src, dtype={"CONC": str})

nca = run_nca(df)
nca.round(4).to_csv(OUT / "nca_individual.csv", index=False)
summarize(nca[nca.COHORT != "FE"]).round(4).to_csv(OUT / "nca_summary_by_cohort.csv", index=False)

sad = nca[nca.COHORT != "FE"]
dl = []
for p in ["Cmax", "AUC0-t", "AUC0-inf"]:
    s = sad[sad.terminal_accepted] if p == "AUC0-inf" else sad
    r = power_model(s.DOSE, s[p]); dl.append({"Parameter": p, **r})
    plots.power_plot(s.DOSE.values, s[p].values, r, OUT / f"power_{p.replace('-', '')}.png", p)
pd.DataFrame(dl).round(4).to_csv(OUT / "dose_linearity.csv", index=False)

fe = nca[nca.COHORT == "FE"]
fe_res = pd.DataFrame([food_effect(fe if p != "AUC0-inf" else fe[fe.terminal_accepted], p)
                       for p in ["Cmax", "AUC0-t", "AUC0-inf"]])
fe_res.round(4).to_csv(OUT / "food_effect.csv", index=False)

plots.mean_plot(df[df.COHORT != "FE"], OUT / "mean_linear.png")
plots.mean_plot(df[df.COHORT != "FE"], OUT / "mean_semilog.png", log=True)
plots.mean_plot(df[df.COHORT == "FE"], OUT / "fe_mean_semilog.png", group="TREATMENT", log=True,
                title="Food effect: mean (+SD) profiles (semi-log)")
plots.individual_plot(df[df.COHORT != "FE"], OUT / "individual_semilog.png")
print(pd.DataFrame(dl)[["Parameter", "beta", "ci_lower", "ci_upper", "conclusion"]].round(3).to_string(index=False))
print(fe_res[["Parameter", "GMR_pct", "CI90_lower", "CI90_upper"]].round(2).to_string(index=False))
