"""Stage 7: how misleading must scans be before GCTA loses? And does a joint model of scans
and deaths help? Fresh histories (seeds 300 and up); the joint model was developed on seeds 0-3.
Usage: python stage7.py [replicates]"""
import sys
from multiprocessing import get_context
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import stage6
from stage6 import P, BAD, FULL, one
from params import Twists
from ada import AdaSettings
from regimes import GCTA
from runs import Run
from stage5 import gains

FIRST = 300
STRENGTH = [0.25, 0.5, 0.75, 1.0]                 # apparent effect of a mirage / real effect of a good drug
WORLDS = {"Honest": (Twists(), {})}
for share in (0.2, 0.4):
    for x in STRENGTH:
        WORLDS[f"{share:.0%} at {x:.0%}"] = (Twists(p_mirage=share, mirage_rate=x * P.good_effect), {})
WORLDS["All at once"] = (Twists(p_mirage=0.4, either_or=True), BAD)
stage6.WORLDS = WORLDS
stage6.MAKE["GCTA + joint model"] = lambda bad: GCTA(**FULL, ada=AdaSettings(joint=True, **bad))
USE = ["Usual care", "Trials, progression", "Trials, survival", "GCTA", "GCTA + death watch", "GCTA + joint model"]


def tipping(df, name, base, share, rng):
    """Mirage strength at which `name` stops beating `base`: linear interpolation, bootstrapped over histories."""
    x = np.r_[0, STRENGTH]
    w = ["Honest"] + [f"{share:.0%} at {s:.0%}" for s in STRENGTH]
    p = df.pivot_table(index="seed", columns=["regime", "condition"], values="mean36")
    d = (p[name][w] - p[base][w]).values

    def cross(m):
        k = np.flatnonzero(m < 0)
        if not len(k):
            return np.inf
        k = k[0]
        return 0.0 if k == 0 else x[k - 1] + (x[k] - x[k - 1]) * m[k - 1] / (m[k - 1] - m[k])
    boot = [cross(d[rng.integers(len(d), size=len(d))].mean(0)) for _ in range(4000)]
    return cross(d.mean(0)), *np.quantile(boot, [.025, .975], method="nearest")


def main(reps):
    seeds = range(FIRST, FIRST + reps)
    out = Run("stage7", P, seeds, regimes=USE, worlds={k: [vars(t), b] for k, (t, b) in WORLDS.items()})
    jobs = [(m, k, c) for c in WORLDS for m in USE for k in seeds]
    with get_context("fork").Pool(11) as pool:
        df = pd.DataFrame(pool.map(one, sorted(jobs, key=lambda j: ("GCTA" not in j[0], "joint" not in j[0])), chunksize=1))
    out.table(df, "by_seed")
    for col, title in (("mean36", "Mean months lived (of 36)"), ("on_mirage", "Patients per mirage drug"),
                       ("good_found", "Good drugs proven")):
        x = df.groupby(["condition", "regime"])[col].mean().unstack().loc[list(WORLDS), USE]
        out.table(x.reset_index(), col)
        out.print(f"\n{title}\n" + x.round(1).to_string())
    a = df.groupby(["condition", "regime"])[["mirages_approved", "mirages_tested"]].sum()
    out.print("\nMirages approved by trials\n" + a[a.mirages_tested > 0].to_string())
    bases = ["Trials, survival", "Trials, progression", "Usual care", "GCTA", "GCTA + death watch"]
    g = pd.concat([gains(df, b) for b in bases])
    out.table(g, "paired_differences")
    for b in bases:
        x = g[g.versus == b].copy()
        x["text"] = [f"{u:+.1f} ±{e:.1f}" for u, e in zip(x.gain, x.plus_minus)]
        out.print(f"\nMonths gained over: {b} (95% interval)\n" + x.pivot(index="condition", columns="regime", values="text")
                  .loc[list(WORLDS), [m for m in USE if m != b]].to_string())
    rng = np.random.default_rng(0)
    tip = pd.DataFrame([dict(regime=m, versus=b, share=s, **dict(zip(("strength", "low", "high"), tipping(df, m, b, s, rng))))
                        for s in (0.2, 0.4) for b in bases[:3] for m in USE[3:]])
    out.table(tip, "tipping")
    out.print("\nMirage strength (share of a good drug's effect) at which GCTA stops winning; inf = never\n"
              + tip.round(2).to_string(index=False))
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
    for ax, s in zip(axes, (0.2, 0.4)):
        w = ["Honest"] + [f"{s:.0%} at {x:.0%}" for x in STRENGTH]
        for m, c in zip(USE, ("#8a8a8a", "#257de0", "#6a4ce2", "#f47230", "#f2a600", "#00b894")):
            ax.plot([0, *STRENGTH], df[df.regime == m].groupby("condition").mean36.mean()[w], "o-", color=c, label=m)
        ax.set(xlabel="Apparent effect of a mirage / effect of a good drug", title=f"{s:.0%} of not-good drugs are mirages")
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("Mean months lived (of 36)"); axes[1].legend(frameon=False)
    out.figure(fig, "tipping")
    out.finish()


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 12)
