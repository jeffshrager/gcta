"""Stage 5: does it hold up, and where does GCTA lose? All on histories not used before.
Usage: python stage5.py confirm [replicates]    the main contenders on fresh histories
       python stage5.py sweep [replicates]      one condition at a time, easier and harder"""
import sys
from multiprocessing import get_context
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import t as student
from params import Params
from people import People
from world import Scenario
from regimes import run, UsualCare, GCTA
from trials import WatchedRCT, AdaptiveTrial, TrialSettings
from efficiency import Watcher, summary, patients_on
from metrics import mean_survival, switching
from runs import Run

FIRST = 100                                   # seeds 0-99 were used in earlier stages
MAKE = {"Usual care": lambda t: UsualCare(), "Randomized trials": lambda t: WatchedRCT(t),
        "Adaptive trials": lambda t: AdaptiveTrial(t),
        "GCTA, equal access": lambda t: GCTA(lam=0, after_soc=True),
        "GCTA, monthly": lambda t: GCTA(lam=0),
        "GCTA, full": lambda t: GCTA(lam=0, surprise=True, circle_c=True),
        "GCTA, full, single drugs": lambda t: GCTA(lam=0, surprise=True, circle_c=True, pairs=False)}
SWEEP = ["Usual care", "Randomized trials", "Adaptive trials", "GCTA, equal access", "GCTA, full, single drugs"]
CONDITIONS = {                                # world changes, trial changes
    "Default": ({}, {}),
    "Good drugs: 5%": (dict(p_good=0.05), {}), "Good drugs: 25%": (dict(p_good=0.25), {}),
    "Harmful drugs: 0%": (dict(p_harmful=0.0), {}), "Harmful drugs: 50%": (dict(p_harmful=0.5), {}),
    "Scan noise: halved": (dict(load_noise=0.1), {}), "Scan noise: x2.5": (dict(load_noise=0.5), {}),
    "Resistance: rare": (dict(resist_high=0.03), {}), "Resistance: rapid": (dict(resist_low=0.2, resist_high=0.6), {}),
    "Permanent damage: none": (dict(tox_lasting=0.0), {}), "Permanent damage: x5": (dict(tox_lasting=0.5), {}),
    "Patients: 3 a month": (dict(patients_per_month=3.0), {}), "Patients: 16 a month": (dict(patients_per_month=16.0), {}),
    "Trials: small, for big effects": ({}, dict(hazard_ratio=0.45, max_n=65)),
    "Trials: large, for small effects": ({}, dict(hazard_ratio=0.7, max_n=310))}


def one(job):
    name, seed, cond = job
    over, trial = CONDITIONS[cond]
    P = Params(**over)
    s, r = Scenario(P, seed), MAKE[name](TrialSettings(**trial))
    if name != "Usual care":
        r.watch = Watcher(s)
    w = run(s, r, judge=True, people=People(s))
    early = s.arrival < P.arrival_months / 2
    harmful = np.flatnonzero(s.drug_kind == "harmful")
    return dict(regime=name, seed=seed, condition=cond, mean36=mean_survival(w), early=mean_survival(w, early),
                late=mean_survival(w, ~early),
                harmful_months=sum(patients_on(w, d)[1] for d in harmful) / s.n_patients,
                move_was_right=np.mean(w.moves) if w.moves else np.nan, biopsies=len(w.biopsies),
                **switching(w), **summary(w, r.watch))


def compute(jobs):
    order = sorted(jobs, key=lambda j: ("16 a month" not in j[2], "GCTA" not in j[0]))
    with get_context("fork").Pool(10) as pool:
        return pd.DataFrame(pool.map(one, order, chunksize=1))


def gains(df, base):
    """Paired gain over `base`, with a 95% interval, for every condition and regime."""
    rows = []
    for (cond, name), g in df.groupby(["condition", "regime"], sort=False):
        if name == base:
            continue
        b = df[(df.condition == cond) & (df.regime == base)].set_index("seed").mean36
        d = (g.set_index("seed").mean36 - b).dropna()
        rows.append(dict(condition=cond, regime=name, versus=base, gain=d.mean(),
                         plus_minus=student.ppf(.975, len(d) - 1) * d.std() / np.sqrt(len(d)),
                         histories_better=(d > 0).mean()))
    return pd.DataFrame(rows)


def confirm(reps):
    seeds = range(FIRST, FIRST + reps)
    out = Run("stage5-confirm", Params(), seeds, regimes=list(MAKE))
    df = compute([(m, k, "Default") for m in MAKE for k in seeds])
    out.table(df, "by_seed")
    mean = df.drop(columns=["seed", "condition"]).groupby("regime").mean().loc[list(MAKE)]
    out.table(mean.reset_index(), "summary")
    out.print(mean.T.round(2).to_string())
    g = pd.concat([gains(df, b) for b in ("Randomized trials", "Adaptive trials", "GCTA, monthly")])
    g = g[g.regime.str.contains("GCTA")]
    out.table(g, "paired_differences")
    out.print("\n" + g.drop(columns="condition").round(2).to_string(index=False))
    out.finish()


def sweep(reps):
    seeds = range(FIRST, FIRST + reps)
    out = Run("stage5-sweep", Params(), seeds, regimes=SWEEP, conditions=CONDITIONS)
    df = compute([(m, k, c) for c in CONDITIONS for m in SWEEP for k in seeds])
    out.table(df, "by_seed")
    order = list(CONDITIONS)
    for col, title in (("mean36", "Mean months lived (of 36)"), ("patients_per_dud", "Patients per dud drug"),
                       ("good_found", "Good drugs proven"), ("diagnosed_to_find", "Patients diagnosed before proof")):
        x = df.groupby(["condition", "regime"])[col].mean().unstack().loc[order, SWEEP]
        out.table(x.reset_index(), col)
        out.print(f"\n{title}\n" + x.round(2).to_string())
    g = pd.concat([gains(df, b) for b in ("Randomized trials", "Adaptive trials", "Usual care")])
    out.table(g, "paired_differences")
    for b in ("Randomized trials", "Adaptive trials", "Usual care"):
        x = g[g.versus == b].copy()
        x["text"] = [f"{a:+.1f} ±{e:.1f}" for a, e in zip(x.gain, x.plus_minus)]
        x = x.pivot(index="condition", columns="regime", values="text").loc[order]
        out.print(f"\nMonths gained over: {b} (95% interval)\n" + x.to_string())
    fig, axes = plt.subplots(1, 2, figsize=(13, 6), sharey=True)
    y = np.arange(len(order))[::-1]
    for ax, b in zip(axes, ("Randomized trials", "Adaptive trials")):
        for name, c, dy in (("GCTA, full, single drugs", "#d9541e", .13), ("GCTA, equal access", "#e0b01e", -.13)):
            x = g[(g.versus == b) & (g.regime == name)].set_index("condition").loc[order]
            ax.errorbar(x.gain, y + dy, xerr=x.plus_minus, fmt="o", color=c, label=name)
        ax.axvline(0, color="#888888", lw=1)
        ax.set(title=f"Compared with {b.lower()}", xlabel="Months of life gained, of 36 (95% interval)")
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_yticks(y, order); axes[0].legend(frameon=False, loc="lower right")
    out.figure(fig, "where_gcta_wins_and_loses")
    out.finish()


if __name__ == "__main__":
    reps = int(sys.argv[2]) if len(sys.argv) > 2 else None
    confirm(reps or 30) if sys.argv[1] == "confirm" else sweep(reps or 8)
