import numpy as np, pandas as pd, pytest, pathlib
from params import Params
from world import Scenario
from regimes import run, UsualCare, GCTA
from trials import RCT, AdaptiveTrial, WatchedRCT
from people import People, PeopleSettings
from circle_c import CircleSettings
from metrics import mean_survival

P = Params(arrival_months=50, followup_months=12)


def test_perfect_compliance_reproduces_stage3():
    """The stage 4 machinery changes nothing when it is switched off."""
    old = pd.read_csv(pathlib.Path(__file__).parents[1] / "runs/20261222230724-stage3/by_seed.csv")
    was = old[(old.regime == "GCTA 2: + re-decide monthly") & (old.seed == 0)].mean36.item()
    assert np.isclose(mean_survival(run(Scenario(Params(), 0), GCTA(lam=0))), was)


def test_nobody_overrides_when_set_to_zero():
    s = Scenario(P, 1)
    never = People(s, PeopleSettings(hunch=0, whim=0, dropout=0))
    for make in (UsualCare, RCT, GCTA):
        assert np.array_equal(run(s, make()).given, run(s, make(), people=never).given)


def test_overrides_steer_the_right_patients():
    s = Scenario(P, 1); ppl = People(s, PeopleSettings(hunch=1.0, whim=0))
    w = run(s, GCTA(), people=ppl)
    assert ppl.overrides > 20
    new = (w.given[:, :, 0] >= P.n_standard_drugs).sum(0)
    on = np.maximum((w.given[:, :, 0] >= 0).sum(0), 1)
    share = new / on
    plain = ~ppl.frail & ~ppl.aggressive
    assert share[ppl.frail].mean() < share[plain].mean() < share[ppl.aggressive & ~ppl.frail].mean()


@pytest.mark.parametrize("make", [RCT, AdaptiveTrial, WatchedRCT, UsualCare])
def test_trials_cope_with_noncompliance(make):
    s = Scenario(P, 2); ppl = People(s)
    w = run(s, make(), people=ppl)
    assert ppl.overrides > 0
    if make is RCT:
        r = make(); run(s, r, people=People(s))
        assert r.log


def test_equal_access_waits_for_progression():
    s = Scenario(P, 1); w = run(s, GCTA(after_soc=True))
    for i in range(s.n_patients):
        g = w.given[s.arrival[i]:, i, 0]
        n = np.flatnonzero(g >= P.n_standard_drugs)
        if len(n):
            assert (g[:n[0]] >= 0).any() and g[0] < P.n_standard_drugs


def test_surprise_is_rare_when_the_model_is_right_and_commoner_when_not():
    from test_ada import CLEAN
    rate = []
    for over in ({**CLEAN, "arrival_months": 50, "followup_months": 12}, dict(arrival_months=50, followup_months=12)):
        r = GCTA(surprise=True); run(Scenario(Params(**over), 2), r)
        rate.append(r.ada.n_alarms / r.ada.zz[1])
    assert 0 < rate[0] < 0.06 and rate[1] > rate[0]


def test_circle_c_keeps_to_budget_and_improvises():
    s = Scenario(P, 1); r = GCTA(surprise=True, circle_c=True); w = run(s, r)
    per_month = np.bincount([m for _, m in w.biopsies])
    assert 0 < per_month.max() <= CircleSettings().per_month
    assert (w.given[:, :, 1] >= 0).any() or any((w.given[:, :, 0] >= 0).any(0))
    assert np.array_equal(s.assay_month, Scenario(P, 1).assay_month)      # the scenario itself is untouched


def test_circle_c_can_bring_in_a_useful_test():
    """With a strong drug aimed at an untestable marker, some history must propose the right test."""
    right = wrong = 0
    for seed in range(4):
        s = Scenario(Params(arrival_months=80, followup_months=6, new_assays_per_month=1e-4, p_good=0.6), seed)
        r = GCTA(surprise=True, circle_c=True); w = run(s, r)
        targets = set(s.target[s.drug_kind == "good"])
        for k, _ in w.proposed:
            right += k in targets; wrong += k not in targets
    assert right > wrong


def test_dropout_is_not_random():
    s = Scenario(P, 1); ppl = People(s, PeopleSettings(dropout=0.2))
    leave = lambda who, treated: np.mean([ppl.drops_out(i, s.arrival[i] + m, treated) for i in who for m in range(10)])
    fit, frail = np.flatnonzero(~ppl.frail), np.flatnonzero(ppl.frail)
    assert leave(fit, 0) > 1.5 * leave(fit, 1) and leave(frail, 1) > 1.5 * leave(fit, 1)


def test_circle_c_can_be_limited_to_single_drugs():
    s = Scenario(P, 1)
    w = run(s, GCTA(lam=0, surprise=True, circle_c=True, pairs=False))
    assert len(w.biopsies) and (w.given[:, :, 1] == -1).all()
