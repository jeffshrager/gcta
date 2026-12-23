"""Stage 2: can the Adaptive Decision Algorithm learn? Drugs are handed out at random
here (10% of courses are no treatment), so this tests learning, not care.
Usage: python stage2.py [replicates]"""
import sys
from multiprocessing import get_context
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from params import Params
from world import Scenario
from regimes import run, RandomDrugs
from runs import Run

CLEAN = dict(max_founder_clones=1, resist_low=1e-12, resist_high=1e-11, standard_tolerance=0.0,
             n_assayable_at_start=12, first_month_effect=1.0)
WORLDS = {"Simplified tumors": (CLEAN, "fixed"), "Full world": ({}, "fixed"),
          "Full world, switch on bad scans": ({}, "progression"),
          "Full world, no claimed targets": (dict(p_claim_right=0.0), "fixed")}


def one(job):
    world, seed = job
    over, switch = WORLDS[world]
    s = Scenario(Params(**over), seed)
    months_on, path = np.zeros(s.n_drugs), []

    def watch(ada, obs):
        if ada.last is not None:
            d = ada.last[2][:, 0]
            np.add.at(months_on, d[d >= 0], 1)
        for d in np.flatnonzero((s.drug_kind == "good") & (s.drug_month <= obs.month)):
            m, sd = ada.marker_effects()
            path.append(dict(world=world, seed=seed, drug=d, patient_months=months_on[d],
                             found=np.argmin(m[d]) == s.target[d]))
    r = RandomDrugs(switch, p_none=0.1, watch=watch)
    run(s, r)
    m, sd = r.ada.marker_effects()
    rows = []
    for d in range(s.params.n_standard_drugs, s.n_drugs):
        for k in range(r.ada.M):
            hit = k == s.target[d]
            rows.append(dict(world=world, seed=seed, drug=d, kind=s.drug_kind[d], marker=k, is_target=hit,
                             true=-s.target_kill[d] * hit, estimate=m[d, k], sd=sd[d, k]))
    tox = [dict(world=world, seed=seed, kind=s.drug_kind[d], rate=r.ada.toxm.mean[d * (r.ada.M + 1)])
           for d in range(s.n_drugs)]
    return rows, path, tox, dict(world=world, seed=seed, surprise_ratio=r.ada.zz[0] / r.ada.zz[1])


def main(reps):
    out = Run("stage2", Params(), range(reps), worlds={k: [v[0], v[1]] for k, v in WORLDS.items()})
    with get_context("fork").Pool(10) as pool:
        got = pool.map(one, [(w, k) for w in WORLDS for k in range(reps)], chunksize=1)
    eff, path, tox = [pd.DataFrame([x for g in got for x in g[n]]) for n in range(3)]
    fit = pd.DataFrame([g[3] for g in got])
    for df, name in ((eff, "marker_effects"), (tox, "toxicity"), (fit, "calibration")):
        out.table(df, name)

    eff["z"] = (eff.estimate - eff.true) / eff.sd
    good = eff[eff.is_target & (eff.kind == "good")]
    bins = [0, 25, 50, 100, 200, 400, 1e9]
    labels = ["<25", "25-50", "50-100", "100-200", "200-400", "400+"]
    path["exposure"] = pd.cut(path.patient_months, bins, right=False, labels=labels)
    # one vote per drug and bin, so that slow-moving drugs don't dominate
    found = path.groupby(["world", "exposure", "seed", "drug"], observed=True).found.mean() \
        .groupby(["world", "exposure"], observed=True).mean().unstack("exposure").loc[list(WORLDS)][labels]
    out.table(found.reset_index(), "target_found_by_exposure")
    t = tox.assign(harmful=tox.kind == "harmful").groupby(["world", "harmful"]).rate.mean().unstack()
    summary = pd.DataFrame(dict(
        coverage90_all=eff.groupby("world").z.apply(lambda z: (z.abs() < 1.645).mean()),
        coverage90_good_targets=good.groupby("world").z.apply(lambda z: (z.abs() < 1.645).mean()),
        true_effect=good.groupby("world").true.mean(), estimated=good.groupby("world").estimate.mean(),
        prediction_error_ratio=fit.groupby("world").surprise_ratio.mean(),
        tox_rate_ordinary=t[False], tox_rate_harmful=t[True])).loc[list(WORLDS)]
    out.table(summary.reset_index(), "summary")
    out.print(summary.round(3).T.to_string())
    out.print("\nHow often a good drug's real target is its top-ranked marker, by patient-months on the drug")
    out.print(found.round(2).to_string())

    fig, ax = plt.subplots(1, 2, figsize=(13, 5))
    for w, c in (("Simplified tumors", "#2a6fbb"), ("Full world", "#e08a1e")):
        g = good[good.world == w]
        ax[0].errorbar(-g.true, -g.estimate, 1.645 * g.sd, fmt="o", ms=4, color=c, alpha=.6, lw=.8, label=w)
    top = -good.true.min() * 1.1
    ax[0].plot([0, top], [0, top], color="#888888", lw=1)
    ax[0].set(xlabel="True effect of good drug on its target (log kill per month)",
              ylabel="Estimated effect, 90% interval", title="Good drugs: estimated vs. true effect")
    ax[0].legend(frameon=False)
    for (w, r), c, ls in zip(found.iterrows(), ["#2a6fbb", "#e08a1e", "#2e8b57", "#8a5fb0"], ["-", "-", "--", ":"]):
        ax[1].plot(labels, r, ls, marker="o", color=c, label=w)
    ax[1].set(ylim=(0, 1.02), xlabel="Patient-months on the drug", ylabel="Share of good drugs",
              title="Real target ranked first")
    ax[1].legend(frameon=False)
    for x in ax:
        x.spines[["top", "right"]].set_visible(False)
    out.figure(fig, "learning")
    out.finish()


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 8)
