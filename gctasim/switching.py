"""Does GCTA thrash? Looks only at how often treatment changes, never at survival,
so that it could be run before the disease was locked.
Usage: python switching.py [replicates]"""
import sys
from multiprocessing import get_context
import pandas as pd
from params import Params
from world import Scenario
from regimes import run, GCTA, UsualCare, Oracle
from ada import AdaSettings
from metrics import switching
from runs import Run

RULES = {"no switching cost": (0, 0), "flat 0.25": (.25, 0), "0.25 + settling 0.5": (.25, .5),
         "0.25 + settling 1.0 (default)": (.25, 1.), "0.25 + settling 2.0": (.25, 2.)}


def one(job):
    rule, seed = job
    if rule in RULES:
        a, b = RULES[rule]
        r = GCTA(ada=AdaSettings(switch_cost=a, settle_cost=b))
    else:
        r = UsualCare() if rule == "usual care" else Oracle(pairs=False)
    w = run(Scenario(Params(), seed), r)
    cost = r.ada.load.mean[2] if rule in RULES else float("nan")
    return dict(rule=rule, seed=seed, **switching(w), learned_starting_cost=cost)


if __name__ == "__main__":
    reps = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    out = Run("switching", Params(), range(reps), rules=RULES)
    with get_context("fork").Pool(10) as pool:
        got = pd.DataFrame(pool.map(one, [(r, k) for r in [*RULES, "usual care", "oracle, one drug"]
                                          for k in range(reps)], chunksize=1))
    out.table(got, "by_seed")
    s = got.drop(columns="seed").groupby("rule", sort=False).mean()
    out.table(s.reset_index(), "summary")
    out.print(s.round(3).to_string())
    out.finish()
