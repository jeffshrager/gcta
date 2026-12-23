"""Who gets the drugs that turn out not to be good, and why?
Usage: python duds.py [replicates]"""
import sys
from multiprocessing import get_context
import numpy as np
import pandas as pd
from params import Params
from people import People
from world import Scenario
from regimes import run
from trials import TrialSettings
from runs import Run
from stage5 import MAKE, FIRST

CASES = [("Randomized trials", True), ("GCTA, equal access", True), ("GCTA, full, single drugs", True),
         ("GCTA, full, single drugs", False)]


def one(job):
    name, overrides, seed = job
    s = Scenario(Params(), seed)
    ppl, forced = None, set()
    if overrides:
        ppl = People(s)
        choose = ppl.choose

        def noted(obs, was, advice, available, protected=()):
            out, why = choose(obs, was, advice, available, protected)
            for n in np.flatnonzero((out != advice).any(1)):
                forced.add((int(obs.ids[n]), int(out[n, 0])))
            return out, why
        ppl.choose = noted
    w = run(s, MAKE[name](TrialSettings()), people=ppl)
    rows = []
    for d in np.flatnonzero((np.arange(s.n_drugs) >= 3) & (s.drug_month <= 84) & (s.drug_kind != "good")):
        g = (w.given == d).any(2)
        pts = np.flatnonzero(g.any(0))
        first = [np.flatnonzero(g[:, p])[0] for p in pts]
        match = [any(s.drug_kind[e] == "good" and s.drug_month[e] <= m and s.clone_markers[p, 0, s.target[e]]
                     for e in range(s.n_drugs)) for p, m in zip(pts, first)]
        rows.append(dict(regime=name + ("" if overrides else ", all comply"), kind=s.drug_kind[d], seed=seed,
                         patients=len(pts), never_tried=len(pts) == 0, patient_months=g.sum(),
                         by_override=sum((int(p), int(d)) in forced for p in pts),
                         no_good_match_yet=len(pts) - sum(match)))
    return rows


if __name__ == "__main__":
    reps = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    seeds = range(FIRST, FIRST + reps)
    out = Run("duds", Params(), seeds, cases=CASES)
    with get_context("fork").Pool(5) as pool:
        df = pd.DataFrame([x for r in pool.map(one, [(*c, k) for c in CASES for k in seeds], chunksize=1) for x in r])
    out.table(df, "by_drug")
    g = df.groupby(["regime", "kind"], sort=False)
    t = g[["patients", "never_tried"]].mean()
    t["patients_if_tried"] = df[~df.never_tried].groupby(["regime", "kind"]).patients.mean()
    n = g.patients.sum()
    t["months_each"] = g.patient_months.sum() / n
    t["share_by_override"] = g.by_override.sum() / n
    t["share_no_good_match_yet"] = g.no_good_match_yet.sum() / n
    out.table(t.reset_index(), "summary")
    out.print(t.round(2).to_string())
    out.finish()
