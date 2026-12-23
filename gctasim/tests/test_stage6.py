import numpy as np, pytest
from params import Params, Twists
from world import Scenario, World, log_load
from regimes import run, GCTA, UsualCare
from trials import WatchedRCT, TrialSettings
from ada import AdaSettings
from people import People

P = Params(arrival_months=50, followup_months=12)
FULL = dict(lam=0, surprise=True, circle_c=True, pairs=False)


def give(s, drug, months, pick=lambda s: s.arrival == 0):
    w, loads = World(s), []
    for _ in range(months):
        o = w.observe(); loads.append(dict(zip(o.ids, o.load)))
        d = np.full((len(o.ids), 2), -1); d[:, 0] = drug; w.step(o.ids, d)
    return w, loads


def test_twists_leave_patients_and_luck_alone():
    a, b = Scenario(P, 1), Scenario(P, 1, Twists(p_mirage=0.5, either_or=True))
    for k in ("arrival", "clone_markers", "clone_size", "growth", "tox", "target", "death_threshold"):
        assert np.array_equal(getattr(a, k), getattr(b, k)), k


def test_mirage_fools_the_scan_only():
    q = Params(arrival_months=50, followup_months=12, load_noise=0, mediocre_effect=0, hazard_a=-20, load_floor=-50)
    s = Scenario(q, 1, Twists(p_mirage=1.0))
    d = np.flatnonzero((s.drug_kind == "mirage") & (s.drug_month == 0))[0]
    w, loads = give(s, d, 8)
    i = np.flatnonzero((s.arrival == 0) & (w.death_month < 0))
    assert len(i)
    for p in i:
        assert loads[7][p] < loads[0][p] and log_load(w.size[p]) > log_load(s.clone_size[p])


def test_either_or_needs_exactly_one_marker():
    s = Scenario(P, 1, Twists(either_or=True))
    d = P.n_standard_drugs
    mk = np.zeros((4, P.n_markers), bool)
    mk[1, s.target[d]] = mk[2, s.partner[d]] = True; mk[3, [s.target[d], s.partner[d]]] = True
    assert list(s.hits(mk, np.full(4, d))) == [False, True, True, False]


def approvals(endpoint, seeds, twists, kind):
    got = []
    for k in seeds:
        r = WatchedRCT(TrialSettings(endpoint=endpoint, max_months=60)); s = Scenario(Params(), k, twists); run(s, r)
        got += [x["approved"] for x in r.log if x["phase"] == 2 and s.drug_kind[x["drug"]] == kind]
    return np.mean(got), len(got)


def test_survival_endpoint_sees_through_mirages():
    tw = Twists(p_mirage=0.5)
    fooled, n1 = approvals("progression", range(3), tw, "mirage")
    wise, n2 = approvals("survival", range(3), tw, "mirage")
    print(fooled, n1, wise, n2)
    assert n1 >= 5 and n2 >= 3 and fooled > 0.6 and wise < 0.25


def test_watching_deaths_exposes_mirages():
    s = Scenario(Params(), 1, Twists(p_mirage=0.4))
    r = GCTA(**FULL, ada=AdaSettings(watch_deaths=True)); run(s, r)
    ratio, used = r.ada.death_ratio(), r.ada.expected > 2
    fake = s.drug_kind == "mirage"
    assert (fake & used).any() and ratio[fake & used].mean() > 1.2 * ratio[~fake & used].mean()


def test_missing_and_late_reports():
    s = Scenario(P, 1)
    full, poor = GCTA(**FULL), GCTA(**FULL, ada=AdaSettings(report_missing=0.4, report_lag=3))
    a, b = run(s, full), run(s, poor)
    assert 0.4 < poor.ada.zz[1] / full.ada.zz[1] < 0.8
    assert not np.array_equal(a.given, b.given)


def test_safety_stop_withdraws_harmful_drugs_for_everyone():
    s = Scenario(Params(p_harmful=0.4), 2)
    r = GCTA(**FULL, safety_stop=True); w = run(s, r, people=People(s))
    assert r.stopped and np.mean([s.drug_kind[d] == "harmful" for d in r.stopped]) > 0.7
    last = w.given[-20:]
    assert not np.isin(last, list(r.stopped)).any()
