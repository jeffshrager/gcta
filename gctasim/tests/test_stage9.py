import numpy as np
from params import Params
from world import Scenario
from regimes import run, GCTA
from ada import AdaSettings
from stage9 import Told

P = Params(arrival_months=40, followup_months=12)


def test_zero_width_equipoise_is_selfish():
    a, b = [run(Scenario(P, 1), GCTA(lam=0, equipoise=e)) for e in (None, 0.0)]
    assert np.array_equal(a.given, b.given)


def test_equipoise_gives_up_no_more_than_its_width():
    class Checked(GCTA):
        def decide(self, obs):
            out = super().decide(obs)
            cur = np.array([self.now.get(i, (-2, -2)) for i in obs.ids]).reshape(-1, 2)
            rk = self.ada.rank(obs, current=cur, lam=0)
            k = (rk.options[None] == out[:, None]).all(2).argmax(1)
            lost.extend(rk.score.max(1) - rk.score[np.arange(len(out)), k])
            return out
    lost = []
    r = Checked(lam=0, equipoise=0.5); run(Scenario(P, 1), r)
    assert max(lost) <= 0.5 + 1e-9 and max(lost) > 0 and r.changed > 0


def test_value_of_information_prefers_the_unknown_and_ignores_the_known():
    seen = []

    class Checked(GCTA):
        def decide(self, obs):
            out = super().decide(obs)
            if obs.month == 30:
                o = np.array([[-1, -1]] + [[d, -1] for d in obs.drugs])
                b = self.ada.rank(obs, options=o, lam=0).benefit
                seen.append((self.ada.value_of_information(obs, o, b), self.ada.own_variance(obs, o)))
            return out
    run(Scenario(P, 1), Checked(lam=0))
    v, own = seen[0]
    assert (v >= 0).all() and np.allclose(v[:, 0], 0, atol=1e-6) and v[:, 4:].max() > 0
    assert np.allclose(own[:, 0], 0)


def test_told_knows_the_truth():
    s = Scenario(P, 1); r = Told(lam=0); r.scenario = s
    run(s, r)
    e, _ = r.ada.marker_effects()
    good = [d for d in np.flatnonzero(s.drug_kind == "good") if d < r.ada.D]
    assert good
    for d in good:
        assert e[d].argmin() == s.target[d] and abs(e[d].min() + s.target_kill[d]) < 0.08


def test_every_rule_survives_months_without_patients():
    from stage9 import RULES
    empty = 0
    for seed in range(4):
        s = Scenario(Params(patients_per_month=0.3, arrival_months=15, followup_months=6), seed)
        empty += s.arrival.min() > 0 if s.n_patients else 1
        for make in RULES.values():
            r = make()
            if isinstance(r, Told):
                r.scenario = s
            run(s, r)
    assert empty
