"""Stage 4: trials against GCTA when doctors and patients have minds of their own.
Usage: python stage4.py [replicates]           the comparison
       python stage4.py [replicates] hunches   how strongly doctors act on hunches"""
import sys
from multiprocessing import get_context
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from params import Params
from people import People, PeopleSettings
from world import Scenario
from regimes import run, UsualCare, GCTA, Oracle
from trials import WatchedRCT, AdaptiveTrial
from efficiency import Watcher, summary, patients_on
from metrics import survival_curve, mean_survival, switching
from runs import Run

P = Params()
MAKE = {"Usual care": UsualCare, "Randomized trials": WatchedRCT, "Adaptive trials": AdaptiveTrial,
        "GCTA, equal access": lambda: GCTA(lam=0, after_soc=True),
        "GCTA 2: re-decide monthly": lambda: GCTA(lam=0),
        "GCTA 3: + information gain": lambda: GCTA(),
        "GCTA 4: + randomize close calls": lambda: GCTA(randomize=True),
        "GCTA 5: + surprise": lambda: GCTA(randomize=True, surprise=True),
        "GCTA 6: + circle C": lambda: GCTA(randomize=True, surprise=True, circle_c=True),
        "GCTA 2 + surprise + circle C": lambda: GCTA(lam=0, surprise=True, circle_c=True),
        "Oracle (all comply)": lambda: Oracle(pairs=True)}


def one(job):
    name, seed, hunch = job
    s, r = Scenario(P, seed), MAKE[name]()
    if "GCTA" in name or "trials" in name:
        r.watch = Watcher(s)
    ppl = None if "Oracle" in name else People(s, PeopleSettings(hunch=hunch))
    w = run(s, r, judge=True, people=ppl)
    early = s.arrival < P.arrival_months / 2
    harmful = np.flatnonzero(s.drug_kind == "harmful")
    row = dict(regime=name, seed=seed, hunch=hunch, mean36=mean_survival(w), early=mean_survival(w, early),
               late=mean_survival(w, ~early),
               harmful_months=sum(patients_on(w, d)[1] for d in harmful) / s.n_patients,
               overrides=ppl.overrides / s.n_patients if ppl else 0,
               move_was_right=np.mean(w.moves) if w.moves else np.nan, biopsies=len(w.biopsies),
               tests_proposed=len(w.proposed), **switching(w), **summary(w, r.watch))
    log = [dict(regime=name, seed=seed, hunch=hunch, kind=s.drug_kind[x["drug"]], **x) for x in getattr(r, "log", [])]
    tenth = [x.mean() for x in np.array_split(np.minimum(w.survival()[0], P.window), 10)]
    return row, survival_curve(w, 60), tenth, log


def paired(df, a, b, col="mean36"):
    from scipy.stats import t
    d = (df[df.regime == a].set_index("seed")[col] - df[df.regime == b].set_index("seed")[col]).dropna()
    return d.mean(), t.ppf(.975, len(d) - 1) * d.std() / np.sqrt(len(d))


def compute(jobs):
    # longest first, so that no worker is left finishing alone
    order = sorted(jobs, key=lambda j: -("Oracle" in j[0]) * 2 - ("GCTA" in j[0]))
    with get_context("fork").Pool(10) as pool:
        got = dict(zip(order, pool.map(one, order, chunksize=1)))
    return [got[j] for j in jobs]


def comparison(reps):
    out = Run("stage4", P, range(reps), regimes=list(MAKE), people=vars(PeopleSettings()))
    h = PeopleSettings().hunch
    got = compute([(m, k, h) for m in MAKE for k in range(reps)])
    df = pd.DataFrame([g[0] for g in got])
    out.table(df, "by_seed")
    log = pd.DataFrame([x for g in got for x in g[3]])
    out.table(log, "trial_log")
    mean = df.drop(columns=["seed", "hunch"]).groupby("regime", sort=False).mean()
    lo, hi = mean.mean36.iloc[0], mean.mean36.iloc[-1]
    mean.insert(1, "gap_closed", (mean.mean36 - lo) / (hi - lo))
    out.table(mean.reset_index(), "summary")
    out.print(mean.T.round(2).to_string())
    out.print("\nMonths of life gained within 36, paired by history (95% interval)")
    diff = pd.DataFrame([dict(regime=a, versus=b, gain=g, plus_minus=e) for a in MAKE if "GCTA" in a
                         for b in ("Randomized trials", "Adaptive trials", "GCTA 2: re-decide monthly") if a != b
                         for g, e in [paired(df, a, b)]])
    out.table(diff, "paired_differences")
    out.print(diff.round(2).to_string(index=False))
    out.print("\nPhase 2/3 approval rate by true kind of drug (and number tested)")
    out.print(log[log.phase == 2].groupby(["regime", "kind"]).approved.agg(["mean", "count"]).round(2).to_string())

    show = {"Usual care": "#888888", "Randomized trials": "#2a6fbb", "Adaptive trials": "#8a5fb0",
            "GCTA 2: re-decide monthly": "#e0b01e", "GCTA 6: + circle C": "#d9541e", "Oracle (all comply)": "#2e8b57"}
    fig, ax = plt.subplots(1, 2, figsize=(13, 5))
    names = [m for m in MAKE for _ in range(reps)]
    for m, c in show.items():
        S = np.mean([g[1] for g, n in zip(got, names) if n == m], 0)
        T = np.mean([g[2] for g, n in zip(got, names) if n == m], 0)
        ax[0].step(range(61), S, where="post", color=c, lw=2, label=m)
        ax[1].plot(np.arange(10) * 97 + 48, T, marker="o", color=c, label=m)
    ax[0].set(xlabel="Months since diagnosis", ylabel="Fraction alive", ylim=(0, 1), xlim=(0, 60), title="Survival")
    ax[1].set(xlabel="Patients diagnosed so far", ylabel="Mean months lived (of 36)",
              title="Benefit as patients accumulate")
    for x in ax:
        x.spines[["top", "right"]].set_visible(False); x.legend(frameon=False)
    out.figure(fig, "comparison")
    out.finish()


def hunches(reps):
    levels = [0.0, 0.5, 1.0]
    use = {"Randomized trials": "#2a6fbb", "GCTA 2: re-decide monthly": "#e0b01e",
           "GCTA 3: + information gain": "#e08a1e", "GCTA 4: + randomize close calls": "#d9541e"}
    out = Run("stage4-hunches", P, range(reps), levels=levels, regimes=list(use))
    df = pd.DataFrame([g[0] for g in compute([(m, k, h) for h in levels for m in use for k in range(reps)])])
    out.table(df, "by_seed")
    t = df.groupby(["regime", "hunch"], sort=False)[["mean36", "good_found", "diagnosed_to_find", "patients_per_dud",
                                                     "overrides"]].mean()
    out.table(t.reset_index(), "summary")
    out.print(t.round(2).to_string())
    out.print("\nMonths gained over randomized trials (95% interval)")
    rows = [dict(regime=m, hunch=h, gain=g, plus_minus=e) for h in levels for m in use if m != "Randomized trials"
            for g, e in [paired(df[df.hunch == h], m, "Randomized trials")]]
    out.table(pd.DataFrame(rows), "paired_differences")
    out.print(pd.DataFrame(rows).round(2).to_string(index=False))
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for m, c in use.items():
        ax.plot(levels, t.loc[m].mean36, marker="o", color=c, label=m)
    ax.set(xlabel="Chance that a doctor acts on a hunch", ylabel="Mean months lived (of 36)",
           title="Effect of doctors overriding advice")
    ax.spines[["top", "right"]].set_visible(False); ax.legend(frameon=False)
    out.figure(fig, "hunches")
    out.finish()


if __name__ == "__main__":
    reps = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    hunches(reps) if "hunches" in sys.argv else comparison(reps)
