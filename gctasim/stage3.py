"""Stage 3: trials against GCTA, one GCTA feature at a time. Everyone complies and nobody is
investigated in depth yet, so this is not the final comparison.
Usage: python stage3.py [replicates]"""
import sys
from multiprocessing import get_context
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from params import Params
from world import Scenario
from regimes import run, NoTreatment, UsualCare, GCTA, Oracle
from trials import WatchedRCT, AdaptiveTrial
from efficiency import Watcher, summary, patients_on
from metrics import survival_curve, mean_survival, switching
from runs import Run

P = Params()
MAKE = {"No treatment": NoTreatment, "Usual care": UsualCare, "Randomized trials": WatchedRCT,
        "Adaptive trials": AdaptiveTrial,
        "GCTA 1: open access": lambda: GCTA(redecide=False, lam=0),
        "GCTA 2: + re-decide monthly": lambda: GCTA(lam=0),
        "GCTA 3: + information gain": lambda: GCTA(),
        "GCTA 4: + randomize close calls": lambda: GCTA(randomize=True),
        "Oracle": lambda: Oracle(pairs=False)}
WATCH = [k for k in MAKE if "trials" in k or "GCTA" in k]


def one(job):
    name, seed = job
    s, r = Scenario(P, seed), MAKE[name]()
    if name in WATCH:
        r.watch = Watcher(s)
    w = run(s, r, judge=True)
    early = s.arrival < P.arrival_months / 2
    harmful = np.flatnonzero(s.drug_kind == "harmful")
    row = dict(regime=name, seed=seed, mean36=mean_survival(w), early=mean_survival(w, early),
               late=mean_survival(w, ~early),
               harmful_months=sum(patients_on(w, d)[1] for d in harmful) / s.n_patients,
               moves_off_soc=len(w.moves), move_was_right=np.mean(w.moves) if w.moves else np.nan,
               **switching(w), **summary(w, r.watch))
    log = [dict(regime=name, seed=seed, kind=s.drug_kind[x["drug"]], **x) for x in getattr(r, "log", [])]
    # survival by order of diagnosis, in tenths
    t = np.minimum(w.survival()[0], P.window)
    tenth = [x.mean() for x in np.array_split(t, 10)]
    return row, survival_curve(w, 60), tenth, log


def paired(df, a, b, col="mean36"):
    d = (df[df.regime == a].set_index("seed")[col] - df[df.regime == b].set_index("seed")[col]).dropna()
    from scipy.stats import t
    return d.mean(), t.ppf(.975, len(d) - 1) * d.std() / np.sqrt(len(d))


def main(reps):
    out = Run("stage3", P, range(reps), regimes=list(MAKE))
    jobs = [(m, k) for m in sorted(MAKE, key=lambda m: "GCTA" not in m) for k in range(reps)]
    with get_context("fork").Pool(10) as pool:
        got = dict(zip(jobs, pool.map(one, jobs, chunksize=1)))
    got = [got[m, k] for m in MAKE for k in range(reps)]
    df = pd.DataFrame([g[0] for g in got])
    out.table(df, "by_seed")
    log = pd.DataFrame([x for g in got for x in g[3]])
    out.table(log, "trial_log")
    mean = df.drop(columns="seed").groupby("regime", sort=False).mean()
    lo, hi = mean.mean36["Usual care"], mean.mean36["Oracle"]
    mean.insert(1, "gap_closed", (mean.mean36 - lo) / (hi - lo))
    out.table(mean.reset_index(), "summary")
    out.print(mean.T.round(2).to_string())

    out.print("\nMonths of life gained within 36, paired by history (95% interval)")
    pairs = [(m, b) for m in MAKE for b in ("Usual care", "Randomized trials", "Adaptive trials")
             if m in WATCH and m != b and not ("trials" in m and "trials" in b and m < b)]
    diff = pd.DataFrame([dict(regime=a, versus=b, gain=g, plus_minus=h) for a, b in pairs
                         for g, h in [paired(df, a, b)]])
    out.table(diff, "paired_differences")
    out.print(diff.round(2).to_string(index=False))
    p2 = log[log.phase == 2]
    out.print("\nPhase 2/3 approval rate by true kind of drug (and number tested)")
    out.print(p2.groupby(["regime", "kind"]).approved.agg(["mean", "count"]).round(2).to_string())

    show = {"Usual care": "#888888", "Randomized trials": "#2a6fbb", "Adaptive trials": "#8a5fb0",
            "GCTA 3: + information gain": "#e08a1e", "Oracle": "#2e8b57"}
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


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 10)
