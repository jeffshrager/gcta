"""Stage 1: does the disease behave sensibly? No regimes are compared for merit here."""
import json, sys, time
from multiprocessing import get_context
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from params import Params
from world import Scenario
from regimes import run, NoTreatment, UsualCare, Oracle
from metrics import survival_curve, mean_survival

reps = int(sys.argv[1]) if len(sys.argv) > 1 else 10
p = Params()
out = Path(__file__).parent / "results" / (time.strftime("%Y%m%d%H%M%S") + "-stage1")
out.mkdir(parents=True)
json.dump(dict(params=p.asdict(), seeds=list(range(reps))), open(out / "params.json", "w"), indent=1)
make = [NoTreatment, UsualCare, lambda: Oracle(pairs=False), Oracle]


def one_seed(seed):
    sc, rows = Scenario(p, seed), []
    for f in make:
        r = f(); w = run(sc, r)
        early = sc.arrival < p.arrival_months / 2
        rows.append((r.name, (survival_curve(w, 60), mean_survival(w), mean_survival(w, early),
                              mean_survival(w, ~early), len(w.escapes) / sc.n_patients)))
    return rows


res = {}
with get_context("fork").Pool(min(reps, 6)) as pool:
    for rows in pool.imap(one_seed, range(reps)):
        for name, r in rows:
            res.setdefault(name, []).append(r)
print(f"{'':28}{'median':>7}{'mean36':>8}{'early':>7}{'late':>7}{'12mo':>6}{'36mo':>6}{'60mo':>6}{'escapes/pt':>11}")
fig, ax = plt.subplots(figsize=(8, 5))
for (name, rs), c in zip(res.items(), ["#888888", "#2a6fbb", "#e08a1e", "#2e8b57"]):
    S = np.mean([r[0] for r in rs], 0)
    med = np.argmax(S < .5) if (S < .5).any() else np.nan
    m = np.mean([r[1:] for r in rs], 0)
    print(f"{name:28}{med:7}{m[0]:8.1f}{m[1]:7.1f}{m[2]:7.1f}{S[12]:6.2f}{S[36]:6.2f}{S[60]:6.2f}{m[3]:11.2f}")
    ax.step(range(61), S, where="post", color=c, lw=2)
    ax.annotate(name, (60, S[60]), xytext=(4, 0), textcoords="offset points", color=c, va="center")
ax.set(xlabel="Months since diagnosis", ylabel="Fraction alive", ylim=(0, 1), xlim=(0, 60),
       title=f"Simulated disease: survival ({reps} replicates)")
ax.spines[["top", "right"]].set_visible(False)
fig.savefig(out / "survival.png", dpi=140, bbox_inches="tight")
print(out / "survival.png")
