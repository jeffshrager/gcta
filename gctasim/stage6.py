"""Stage 6: worlds built to break GCTA. Fresh histories (seeds 200 and up).
Usage: python stage6.py [replicates]
Written before any results: every world and version below is reported, whichever way it goes."""
import sys
from multiprocessing import get_context
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from params import Params, Twists
from people import People
from world import Scenario
from regimes import run, UsualCare, GCTA
from trials import WatchedRCT, AdaptiveTrial, TrialSettings
from ada import AdaSettings
from efficiency import Watcher, summary, patients_on
from metrics import mean_survival, switching
from runs import Run
from stage5 import gains

FIRST, P = 200, Params()
BAD = dict(report_missing=0.4, report_lag=3)          # only GCTA suffers this; trials are monitored
WORLDS = {"Default": (Twists(), {}), "Mirages: 20%": (Twists(p_mirage=0.2), {}),
          "Mirages: 40%": (Twists(p_mirage=0.4), {}), "Either-or drugs": (Twists(either_or=True), {}),
          "Bad data for GCTA": (Twists(), BAD),
          "All at once": (Twists(p_mirage=0.4, either_or=True), BAD)}
FULL = dict(lam=0, surprise=True, circle_c=True, pairs=False)
MAKE = {"Usual care": lambda bad: UsualCare(),
        "Trials, progression": lambda bad: WatchedRCT(),
        "Trials, survival": lambda bad: WatchedRCT(TrialSettings(endpoint="survival", max_months=60)),
        "Adaptive trials": lambda bad: AdaptiveTrial(),
        "GCTA, equal access": lambda bad: GCTA(lam=0, after_soc=True, ada=AdaSettings(**bad)),
        "GCTA": lambda bad: GCTA(**FULL, ada=AdaSettings(**bad)),
        "GCTA + safety stop": lambda bad: GCTA(**FULL, safety_stop=True, ada=AdaSettings(**bad)),
        "GCTA + death watch": lambda bad: GCTA(**FULL, ada=AdaSettings(watch_deaths=True, **bad)),
        "GCTA + both": lambda bad: GCTA(**FULL, safety_stop=True, ada=AdaSettings(watch_deaths=True, **bad))}


def one(job):
    name, seed, world = job
    twists, bad = WORLDS[world]
    s, r = Scenario(P, seed, twists), MAKE[name](bad)
    if name != "Usual care":
        r.watch = Watcher(s)
    w = run(s, r, people=People(s))
    n = lambda kind: [patients_on(w, d)[0] for d in np.flatnonzero((s.drug_kind == kind) & (s.drug_month <= 84))]
    log = [x for x in getattr(r, "log", []) if x["phase"] == 2]
    fake = [x["approved"] for x in log if s.drug_kind[x["drug"]] == "mirage"]
    return dict(regime=name, seed=seed, condition=world, mean36=mean_survival(w),
                on_mirage=np.mean(n("mirage") or [np.nan]), on_harmful=np.mean(n("harmful") or [np.nan]),
                on_mediocre=np.mean(n("mediocre") or [np.nan]), mirages_approved=sum(fake), mirages_tested=len(fake),
                **switching(w), **summary(w, r.watch))


def main(reps):
    seeds = range(FIRST, FIRST + reps)
    out = Run("stage6", P, seeds, regimes=list(MAKE), worlds={k: [vars(t), b] for k, (t, b) in WORLDS.items()})
    # bad data touches only GCTA, so other regimes repeat their default runs
    jobs = [(m, k, c) for c in WORLDS for m in MAKE for k in seeds if c != "Bad data for GCTA" or "GCTA" in m]
    with get_context("fork").Pool(10) as pool:
        df = pd.DataFrame(pool.map(one, sorted(jobs, key=lambda j: "GCTA" not in j[0]), chunksize=1))
    same = df[(df.condition == "Default") & ~df.regime.str.contains("GCTA")]
    df = pd.concat([df, same.assign(condition="Bad data for GCTA")], ignore_index=True)
    out.table(df, "by_seed")
    for col, title in (("mean36", "Mean months lived (of 36)"), ("on_mirage", "Patients per mirage drug"),
                       ("on_harmful", "Patients per harmful drug"), ("on_mediocre", "Patients per mediocre drug"),
                       ("patients_per_dud_tried", "Patients per dud, counting only duds tried"),
                       ("good_found", "Good drugs proven"), ("diagnosed_to_find", "Patients diagnosed before proof")):
        x = df.groupby(["regime", "condition"])[col].mean().unstack().loc[list(MAKE), list(WORLDS)]
        out.table(x.reset_index(), col)
        out.print(f"\n{title}\n" + x.round(1).to_string())
    a = df.groupby(["regime", "condition"])[["mirages_approved", "mirages_tested"]].sum()
    out.print("\nMirages approved by trials\n" + a[a.mirages_tested > 0].to_string())
    bases = ["Trials, progression", "Trials, survival", "Adaptive trials", "GCTA"]
    g = pd.concat([gains(df, b) for b in bases])
    out.table(g, "paired_differences")
    for b in bases:
        x = g[g.versus == b].copy()
        x["text"] = [f"{u:+.1f} ±{e:.1f}" for u, e in zip(x.gain, x.plus_minus)]
        x = x.pivot(index="regime", columns="condition", values="text")
        out.print(f"\nMonths gained over: {b} (95% interval)\n" + x.loc[[m for m in MAKE if m != b], list(WORLDS)].to_string())
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.8), sharey=True)
    y = np.arange(len(WORLDS))[::-1]
    for ax, b in zip(axes, bases):
        for name, c, dy in (("GCTA + both", "#2e8b57", .2), ("GCTA", "#d9541e", 0), ("GCTA, equal access", "#e0b01e", -.2)):
            x = g[(g.versus == b) & (g.regime == name)].set_index("condition").loc[list(WORLDS)]
            ax.errorbar(x.gain, y + dy, xerr=x.plus_minus, fmt="o", color=c, label=name)
        ax.axvline(0, color="#888888", lw=1)
        ax.set(title=f"Compared with: {b}", xlabel="Months of life gained, of 36 (95% interval)")
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_yticks(y, list(WORLDS))
    fig.legend(*axes[0].get_legend_handles_labels(), loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(.5, -.06))
    out.figure(fig, "hostile_worlds")
    out.finish()


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 10)
