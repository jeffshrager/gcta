"""Stage 1: does the disease behave sensibly? No regimes are compared for merit here.
Usage: python stage1.py [replicates]"""
import sys
from multiprocessing import get_context
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from params import Params
from world import Scenario
from regimes import run, NoTreatment, UsualCare, Oracle
from metrics import survival_curve, mean_survival
from runs import Run

P = Params()
MAKE = [NoTreatment, UsualCare, lambda: Oracle(pairs=False), Oracle]
COLORS = ["#888888", "#2a6fbb", "#e08a1e", "#2e8b57"]


def one_seed(seed):
    sc, rows, curves = Scenario(P, seed), [], []
    early = sc.arrival < P.arrival_months / 2
    for f in MAKE:
        r = f(); w = run(sc, r)
        S = survival_curve(w, 60)
        rows.append(dict(regime=r.name, seed=seed, patients=sc.n_patients,
                         mean36=mean_survival(w), mean36_early=mean_survival(w, early),
                         mean36_late=mean_survival(w, ~early),
                         escapes_per_patient=len(w.escapes) / sc.n_patients))
        curves += [dict(regime=r.name, seed=seed, month=m, alive=a) for m, a in enumerate(S)]
    return rows, curves


def main(reps):
    out = Run("stage1", P, range(reps))
    with get_context("fork").Pool(min(reps, 10)) as pool:
        got = pool.map(one_seed, range(reps), chunksize=1)
    by_seed = pd.DataFrame([r for g in got for r in g[0]])
    curves = pd.DataFrame([c for g in got for c in g[1]])
    out.table(by_seed, "by_seed")
    mean = curves.groupby(["regime", "month"], sort=False).alive.mean().unstack("month")
    out.table(mean.T.reset_index(), "survival_curves")

    summary = by_seed.groupby("regime", sort=False).mean().drop(columns=["seed", "patients"])
    summary.insert(0, "median", [np.argmax(S < .5) if (S < .5).any() else np.nan for S in mean.values])
    for m in (12, 36, 60):
        summary[f"alive{m}"] = mean[m]
    out.table(summary.reset_index(), "summary")
    out.print(summary.round(2).to_string())

    fig, ax = plt.subplots(figsize=(8, 5))
    for (name, S), c in zip(mean.iterrows(), COLORS):
        ax.step(S.index, S, where="post", color=c, lw=2, label=name)
    ax.legend(frameon=False)
    ax.set(xlabel="Months since diagnosis", ylabel="Fraction alive", ylim=(0, 1), xlim=(0, 60),
           title=f"Simulated disease: survival ({reps} replicates)")
    ax.spines[["top", "right"]].set_visible(False)
    out.figure(fig, "survival")
    out.finish()


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 10)
