"""Stage 9: when does seeking information pay?
Usage: python stage9.py explore [replicates]    many worlds, seeds 500 and up
       python stage9.py few [replicates]        a second look, at rare diseases, seeds 500 and up
       python stage9.py confirm [replicates]    chosen worlds and rules, seeds 600 and up
       python stage9.py default [replicates]    the paper's own world, on the same histories as confirm

"Told everything" is GCTA that is told each drug's true target, strength and toxicity on arrival. Its
lead over the selfish version is the most that ANY way of seeking information could gain.

The confirmation was fixed after both explorations and before any history from seed 600 was run.
Main test: "New choices, value 0.03" against Selfish, 3 patients a month, everyone complies.
Second: "Equipoise 0.25" in the same world. The rest shows how far the effect reaches."""
import sys
from multiprocessing import get_context
import numpy as np
import pandas as pd
from params import Params
from people import People
from world import Scenario
from regimes import run, GCTA
from ada import AdaSettings, Regression
from efficiency import Watcher, summary
from metrics import mean_survival
from runs import Run
from stage5 import gains

Regression.fast = True              # same answers up to rounding; see Regression.quick_inverse


class Told(GCTA):
    scenario = None

    def start(self, params, rng):
        super().start(params, rng)
        s, ada, sure = self.scenario, self.ada, 0.01 ** -2
        grow, M = ada._grow, params.n_markers

        def tell(reg, c, truth):
            reg.XX[c, c] += sure
            reg.Xy[c] += sure * truth

        def grow_and_tell(claimed):
            first = ada.D
            grow(claimed)
            if first == 0:
                tell(ada.load, 1, 0.0)
            for d in range(first, ada.D):
                hit, side = np.zeros(M), np.zeros(M)
                if s.target[d] >= 0:
                    hit[s.target[d]] = s.target_kill[d]
                p0, p1 = 1 - np.exp(-s.tox[d]), 1 - np.exp(-s.tox[d] - s.params.tox_marker_extra)
                side[s.tox_marker[d]] = p1 - p0
                prev = ada.a.typical_prevalence
                c, t = ada.S + d * ada.B, d * (M + 1)
                tell(ada.load, c, -s.base_kill[d] - prev * hit.sum())
                tell(ada.toxm, t, p0 + prev * side.sum())
                for m in range(M):
                    tell(ada.load, c + 1 + m, -hit[m])
                    tell(ada.toxm, t + 1 + m, side[m])
            ada.load.solve(); ada.toxm.solve()
        ada._grow = grow_and_tell


RULES = {"Selfish": lambda: GCTA(lam=0),
         "Random within 0.5": lambda: GCTA(lam=0, randomize=True, close=0.5),
         "Equipoise 0.25": lambda: GCTA(lam=0, equipoise=0.25),
         "Equipoise 0.5": lambda: GCTA(lam=0, equipoise=0.5),
         "Equipoise 1.0": lambda: GCTA(lam=0, equipoise=1.0),
         "Bonus 0.03": lambda: GCTA(lam=0.03), "Bonus 0.1": lambda: GCTA(lam=0.1),
         "Value 0.1": lambda: GCTA(lam=0, ada=AdaSettings(value_info=0.1)),
         "Value 1": lambda: GCTA(lam=0, ada=AdaSettings(value_info=1.0)),
         "Told everything": lambda: Told(lam=0)}
GOODSOC, NOCLAIM, ALIKE = dict(standard_effect=0.18), dict(p_claim_right=0.0), dict(marker_prev_low=0.7, marker_prev_high=0.95, max_founder_clones=1)
FEW, BURST = dict(patients_per_month=3.0), dict(n_new_drugs_at_start=25, new_drugs_per_month=0.0)
WORLDS = {"Default": {}, "Good standard care": GOODSOC, "No claimed targets": NOCLAIM,
          "Patients alike": ALIKE, "Few patients": FEW, "All drugs at start": BURST,
          "Good drugs rare": dict(p_good=0.05), "Good drugs modest": dict(good_effect=0.2),
          "Good care + no claims": GOODSOC | NOCLAIM, "Good care + alike": GOODSOC | ALIKE,
          "Good care + no claims + burst": GOODSOC | NOCLAIM | BURST,
          "Good care + no claims + alike": GOODSOC | NOCLAIM | ALIKE}

comply = dict(comply=True)
FEW_WORLDS = {f"{n} a month": dict(patients_per_month=float(n)) for n in (1, 2, 3, 5)}
FEW_WORLDS |= {"1 a month, 20 years": dict(patients_per_month=1.0, arrival_months=240),
               "1 a month, drugs at start": dict(patients_per_month=1.0) | BURST,
               "3 a month, drugs at start": FEW | BURST,
               "3 a month, no claims": FEW | NOCLAIM,
               "3 a month, noisy scans": FEW | dict(load_noise=0.5),
               "1 a month, all comply": dict(patients_per_month=1.0) | comply,
               "3 a month, all comply": FEW | comply, "8 a month, all comply": comply}
WORLDS |= FEW_WORLDS
RULES |= {"Equipoise 0.1": lambda: GCTA(lam=0, equipoise=0.1), "Bonus 0.01": lambda: GCTA(lam=0.01),
          "Equipoise 0.25, value": lambda: GCTA(lam=0, equipoise=0.25, teach="value"),
          "New choices, value 0.03": lambda: GCTA(lam=0, weigh=0.03),
          "New choices, value 0.3": lambda: GCTA(lam=0, weigh=0.3)}
FEW_RULES = ["Selfish", "Equipoise 0.25", "Equipoise 0.25, value", "New choices, value 0.03",
             "New choices, value 0.3", "Bonus 0.03", "Told everything"]
FEW_FIRST = ["1 a month", "3 a month", "1 a month, 20 years", "1 a month, drugs at start",
             "3 a month, drugs at start", "3 a month, all comply"]


def one(job):
    name, seed, cond = job
    over = dict(WORLDS[cond])
    comply = over.pop("comply", False)
    P = Params(**over)
    s, r = Scenario(P, seed), RULES[name]()
    if isinstance(r, Told):
        r.scenario = s
    r.watch = Watcher(s)
    w = run(s, r, people=None if comply else People(s))
    early = s.arrival < P.arrival_months / 2
    n = max(r.choices, 1)
    return dict(regime=name, seed=seed, condition=cond, mean36=mean_survival(w), early=mean_survival(w, early),
                late=mean_survival(w, ~early), in_equipoise=r.open_choices / n, info_decided=r.changed / n,
                **summary(w, r.watch))


def report(name, first, reps, rules, worlds):
    seeds = range(first, first + reps)
    out = Run(name, Params(), seeds, regimes=rules, worlds={k: WORLDS[k] for k in worlds})
    jobs = [(m, k, c) for c in worlds for m in rules for k in seeds]
    np.random.default_rng(0).shuffle(jobs)              # so that the time left is estimated fairly
    jobs = [(str(m), int(k), str(c)) for m, k, c in jobs]
    with get_context("fork").Pool(8) as pool:
        df = pd.DataFrame(out.map(pool, one, jobs))
    out.table(df, "by_seed")
    for col, title in (("mean36", "Mean months lived (of 36)"), ("patients_per_dud", "Patients per dud"),
                       ("good_found", "Good drugs proven"), ("diagnosed_to_find", "Patients diagnosed before proof"),
                       ("in_equipoise", "Share of new choices in equipoise"), ("info_decided", "Share decided by information")):
        x = df.groupby(["condition", "regime"])[col].mean().unstack().loc[worlds, rules]
        out.table(x.reset_index(), col)
        out.print(f"\n{title}\n" + x.round(2).to_string())
    allg = []
    for col in ("mean36", "early", "late"):
        g = gains(df.assign(mean36=df[col]), "Selfish").assign(patients=col)
        allg.append(g)
        g["text"] = [f"{u:+.1f} ±{e:.1f}" for u, e in zip(g.gain, g.plus_minus)]
        out.print(f"\nMonths gained over Selfish, {dict(mean36='all patients', early='first half', late='second half')[col]}\n"
                  + g.pivot(index="condition", columns="regime", values="text").loc[worlds, rules[1:]].to_string())
    out.table(pd.concat(allg).drop(columns="text"), "paired_differences")
    out.finish()


if __name__ == "__main__":
    reps = int(sys.argv[2]) if len(sys.argv) > 2 else None
    if sys.argv[1] == "explore":
        report("stage9-explore", 500, reps or 10, [r for r in RULES if r == "Selfish" or r not in FEW_RULES or r in
               ("Equipoise 0.25", "Bonus 0.03", "Bonus 0.1", "Told everything")], [w for w in WORLDS if w not in FEW_WORLDS])
    if sys.argv[1] == "few":
        report("stage9-few", 500, reps or 24, FEW_RULES, FEW_FIRST)
    if sys.argv[1] == "confirm":
        report("stage9-confirm", 600, reps or 40, ["Selfish", "Equipoise 0.25", "New choices, value 0.03"],
               ["3 a month, all comply", "1 a month, all comply", "8 a month, all comply", "3 a month",
                "1 a month, drugs at start"])
    if sys.argv[1] == "default":             # added after the confirmation, to complete its table; same histories
        report("stage9-default", 600, reps or 40, ["Selfish", "Equipoise 0.25", "New choices, value 0.03", "Bonus 0.1"],
               ["Default"])
