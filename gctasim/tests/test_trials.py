import numpy as np, pytest
from multiprocessing import get_context
from params import Params
from world import Scenario
from regimes import run, NoTreatment, UsualCare, GCTA, Oracle
from trials import RCT, AdaptiveTrial, TrialSettings, logrank

SHORT = Params(arrival_months=50, followup_months=12)


def test_logrank_against_known_answer():
    """Small example worked by hand: events at 1 (arm 0) and 2 (arm 1), four patients."""
    arm, time, event = np.array([0, 1, 0, 1]), np.array([1, 2, 3, 3]), np.array([True, True, False, False])
    diff = (2 / 4 - 0) + (2 / 3 - 1); var = 1 / 4 + 2 / 9
    assert np.isclose(logrank(arm, time, event), diff / np.sqrt(var))


def test_useless_harmless_drugs_make_regimes_equal():
    p = Params(arrival_months=40, followup_months=12, standard_effect=0, good_effect=0, mediocre_effect=0,
               tox_mean=0, tox_harmful=0, tox_marker_extra=0, resist_low=1e-12, resist_high=1e-11)
    s = Scenario(p, 1)
    base = run(s, NoTreatment()).death_month
    for r in (UsualCare(), RCT(), AdaptiveTrial(), GCTA(), GCTA(randomize=True), GCTA(redecide=False)):
        assert np.array_equal(run(s, r).death_month, base), r.name


@pytest.fixture(scope="module")
def ran():
    s = Scenario(SHORT, 2)
    return {type(r).__name__: (run(s, r), r, s) for r in (RCT(), AdaptiveTrial())}


@pytest.mark.parametrize("which", ["RCT", "AdaptiveTrial"])
def test_trial_rules_are_kept(ran, which):
    w, r, s = ran[which]
    assert r.log and any(x["phase"] == 2 for x in r.log)
    approved = {x["drug"]: x["month"] for x in r.log if x["approved"]}
    first = {}
    for i in range(s.n_patients):
        g = w.given[s.arrival[i]:, i, 0]
        g = g[:(w.death_month[i] - s.arrival[i] + 1)] if w.death_month[i] >= 0 else g
        assert 0 <= g[0] < SHORT.n_standard_drugs or g[0] in approved      # care starts with approved drugs
    enrolled = {x["drug"] for x in r.log} | {t.drug for t in r.trials}
    for d in range(SHORT.n_standard_drugs, s.n_drugs):
        months, _ = np.nonzero(w.given[:, :, 0] == d)
        if len(months):
            assert d in enrolled
    assert (w.given[:, :, 1] == -1).all()


def null_trials(job):
    """Drugs that are all exactly as useless and as toxic as standard ones."""
    cls, seed = job
    p = Params(standard_effect=0, good_effect=0, mediocre_effect=0, p_harmful=0, resist_high=0.01)
    r = (RCT, AdaptiveTrial)[cls](); run(Scenario(p, seed), r)
    return [x["approved"] for x in r.log if x["phase"] == 2]


@pytest.mark.parametrize("cls,limit", [(0, 0.06), (1, 0.06)])
def test_useless_drugs_rarely_approved(cls, limit):
    with get_context("fork").Pool(8) as pool:
        a = np.concatenate(pool.map(null_trials, [(cls, k) for k in range(16)]))
    print("false approvals", a.mean(), "of", len(a))
    assert len(a) > 40 and a.mean() <= limit


def test_trial_records_make_sense():
    """Nobody's trial ends before it begins (it did when controls could rejoin a trial)."""
    seen = []
    class Checked(RCT):
        def close(self, tr, success, month):
            _, time, _ = tr.times(month); seen.append(time.min() if len(time) else 0)
            super().close(tr, success, month)
    run(Scenario(SHORT, 3), Checked())
    assert seen and min(seen) >= 0


def test_watching_does_not_change_the_trial():
    from trials import WatchedRCT
    s = Scenario(SHORT, 4)
    assert np.array_equal(run(s, RCT()).given, run(s, WatchedRCT()).given)


def test_efficiency_measures():
    from efficiency import Watcher, summary, patients_on
    s = Scenario(Params(arrival_months=80, followup_months=12), 1)
    r = GCTA(); r.watch = Watcher(s); w = run(s, r)
    e = summary(w, r.watch)
    assert 0 <= e["good_found"] <= e["good_drugs"] and 0 <= e["reach_second_half"] <= 1
    n = len({i for i in range(s.n_patients) if (w.given[:, i] == 5).any()})
    assert patients_on(w, 5)[0] == n
    none = summary(run(s, UsualCare()))
    assert none["patients_per_dud"] == 0 and none["reach_second_half"] == 0
