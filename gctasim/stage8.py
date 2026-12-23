"""Stage 8: platform trials with a shared control group, and mirages that fool scans only in
patients who carry the drug's target. Fresh histories (seeds 400 and up).
Usage: python stage8.py [replicates]"""
import sys
from multiprocessing import get_context
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import stage6
from stage6 import P, one
from params import Twists
from trials import PlatformTrial, TrialSettings
from runs import Run
from stage5 import gains

FIRST = 400
WORLDS = {"Honest": (Twists(), {})}
for share, x, targeted in ((.4, .5, False), (.4, 1, False), (.2, .5, True), (.2, 1, True), (.4, .5, True), (.4, 1, True)):
    WORLDS[f"{share:.0%} at {x:.0%}, {'carriers' if targeted else 'everyone'}"] = \
        (Twists(p_mirage=share, mirage_rate=x * P.good_effect, mirage_targeted=targeted), {})
stage6.WORLDS = WORLDS
stage6.MAKE["Platform, progression"] = lambda bad: PlatformTrial()
stage6.MAKE["Platform, survival"] = lambda bad: PlatformTrial(TrialSettings(endpoint="survival", max_months=60))
TRIALS = ["Trials, progression", "Trials, survival", "Adaptive trials", "Platform, progression", "Platform, survival"]
USE = ["Usual care", *TRIALS, "GCTA, equal access", "GCTA", "GCTA + death watch"]


def main(reps):
    seeds = range(FIRST, FIRST + reps)
    out = Run("stage8", P, seeds, regimes=USE, worlds={k: vars(t) for k, (t, b) in WORLDS.items()})
    jobs = [(m, k, c) for c in WORLDS for m in USE for k in seeds]
    with get_context("fork").Pool(11) as pool:
        df = pd.DataFrame(pool.map(one, sorted(jobs, key=lambda j: "GCTA" not in j[0]), chunksize=1))
    out.table(df, "by_seed")
    for col, title in (("mean36", "Mean months lived (of 36)"), ("patients_per_dud_tried", "Patients per dud tried"),
                       ("on_mirage", "Patients per mirage drug"), ("good_found", "Good drugs proven"),
                       ("diagnosed_to_find", "Patients diagnosed before proof")):
        x = df.groupby(["regime", "condition"])[col].mean().unstack().loc[USE, list(WORLDS)]
        out.table(x.reset_index(), col)
        out.print(f"\n{title}\n" + x.round(1).to_string())
    a = df.groupby(["regime", "condition"])[["mirages_approved", "mirages_tested"]].sum()
    out.print("\nMirages approved by trials\n" + a[a.mirages_tested > 0].to_string())
    g = pd.concat([gains(df, b) for b in USE if b != "GCTA, equal access"])
    out.table(g, "paired_differences")
    for b in ("Platform, progression", "Platform, survival", "Trials, progression", "Trials, survival", "Usual care"):
        x = g[g.versus == b].copy()
        x["text"] = [f"{u:+.1f} ±{e:.1f}" for u, e in zip(x.gain, x.plus_minus)]
        out.print(f"\nMonths gained over: {b} (95% interval)\n" + x.pivot(index="regime", columns="condition", values="text")
                  .loc[[m for m in USE if m != b], list(WORLDS)].to_string())
    fig, ax = plt.subplots(figsize=(8, 4.5))
    m = df.groupby(["condition", "regime"]).mean36.mean().unstack().loc[list(WORLDS)[::-1]]
    for r, c in (("Trials, survival", "#8a8a8a"), ("Platform, survival", "#6a4ce2"), ("GCTA", "#f47230"), ("GCTA + death watch", "#f2a600")):
        ax.plot(m[r], range(len(m)), "o", ms=8, color=c, label=r)
    ax.set_yticks(range(len(m)), m.index); ax.set_xlabel("Mean months lived (of 36)")
    ax.spines[["top", "right"]].set_visible(False); ax.legend(frameon=False)
    out.figure(fig, "platform")
    out.finish()


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 16)
