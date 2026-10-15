"""Concentration-time plots (linear and semi-log, individual and mean +/- SD)."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from .nca import clean_conc

plt.rcParams["font.family"] = "serif"
plt.rcParams["font.serif"] = ["Times New Roman", "DejaVu Serif"]


def mean_plot(df, path, group="COHORT", log=False, title=None):
    d = df.copy(); d["C"] = clean_conc(d["CONC"])
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for g, gd in d.groupby(group, sort=False):
        s = gd.groupby("TIME")["C"].agg(["mean", "std"]).reset_index()
        if log:
            s = s[s["mean"] > 0]
            ax.errorbar(s.TIME, s["mean"], yerr=[np.zeros(len(s)), s["std"]], marker="o", ms=3, capsize=2, label=g)
        else:
            ax.errorbar(s.TIME, s["mean"], yerr=s["std"], marker="o", ms=3, capsize=2, label=g)
    if log:
        ax.set_yscale("log")
    ax.set_xlabel("Time (h)"); ax.set_ylabel("Concentration (ng/mL)")
    ax.set_title(title or ("Mean (+SD) concentration-time profiles" + (" (semi-log)" if log else "")))
    ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(path, dpi=150); plt.close(fig)


def individual_plot(df, path, log=True):
    d = df.copy(); d["C"] = clean_conc(d["CONC"])
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for (s, p), gd in d.groupby(["SUBJECT", "PERIOD"]):
        gd = gd[gd.C > 0] if log else gd
        ax.plot(gd.TIME, gd.C, lw=0.8, alpha=0.6)
    if log:
        ax.set_yscale("log")
    ax.set_xlabel("Time (h)"); ax.set_ylabel("Concentration (ng/mL)")
    ax.set_title("Individual concentration-time profiles" + (" (semi-log)" if log else ""))
    fig.tight_layout(); fig.savefig(path, dpi=150); plt.close(fig)


def power_plot(dose, pk, fit, path, label):
    fig, ax = plt.subplots(figsize=(5.5, 4.5))
    ax.scatter(np.log(dose), np.log(pk), s=14)
    xs = np.linspace(np.log(min(dose)), np.log(max(dose)), 50)
    ax.plot(xs, fit["alpha"] + fit["beta"] * xs, "r-", label=f"beta = {fit['beta']:.3f}")
    ax.set_xlabel("ln(Dose)"); ax.set_ylabel(f"ln({label})"); ax.legend()
    ax.set_title(f"Power model: {label}"); fig.tight_layout(); fig.savefig(path, dpi=150); plt.close(fig)
