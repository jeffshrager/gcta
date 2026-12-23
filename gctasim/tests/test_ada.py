import numpy as np, pytest
from multiprocessing import get_context
from params import Params
from world import Scenario, World
from regimes import run, RandomDrugs
from ada import ADA, AdaSettings

# A world that matches the ADA's assumptions: one clone, no escape, no wearing off, all markers tested
CLEAN = dict(max_founder_clones=1, resist_low=1e-12, resist_high=1e-11, standard_tolerance=0.0,
             n_assayable_at_start=12, first_month_effect=1.0, arrival_months=60, followup_months=12)


def true_effects(s):
    t = np.zeros((s.n_drugs, s.params.n_markers))
    new = np.flatnonzero(s.target >= 0)
    t[new, s.target[new]] = -s.target_kill[new]
    return t


def test_matches_brute_force_posterior():
    """The filter's answer equals the textbook one computed with full covariance matrices."""
    p = Params(**{**CLEAN, "arrival_months": 6, "followup_months": 8, "patients_per_month": 4,
                  "new_drugs_per_month": 1e-9, "load_floor": -50.0})
    s = Scenario(p, 1)
    a = AdaSettings(pool_strength=1e12)
    log = []
    r = RandomDrugs("progression", ada=a, watch=lambda ada, o: log.append(o))
    w = run(s, r)
    ada, n = r.ada, r.ada.load.n
    A, b = np.diag([ada.load.sd[g] ** -2.0 for g in ada.load.group]), None
    b = np.diag(A) * ada.load.m0
    for pid in range(s.n_patients):
        ys, xs, exp = [], [], np.zeros(s.n_drugs)
        for o in log:
            if pid in o.ids:
                k = list(o.ids).index(pid)
                ys.append(o.load[k])
                d = w.given[o.month, pid, 0]
                x = np.zeros(n); x[:2] = 1
                x[2] = o.month == 0 or w.given[o.month - 1, pid, 0] != d
                c = ada.S + d * ada.B
                x[c], x[c + 1:c + 1 + ada.M], x[c + ada.M + 1] = 1, o.markers[k] - a.typical_prevalence, np.log1p(exp[d])
                exp[d] += 1
                xs.append(x)
        T = len(ys) - 1
        if T < 1:
            continue
        t = np.arange(1, T + 1)
        V = a.own_growth_sd ** 2 * np.outer(t, t) + a.shock_sd ** 2 * np.minimum.outer(t, t) \
            + p.load_noise ** 2 * (np.eye(T) + 1)
        X, y = np.cumsum(xs[:T], 0), np.array(ys[1:]) - ys[0]
        A += X.T @ np.linalg.solve(V, X); b += X.T @ np.linalg.solve(V, y)
    assert np.allclose(ada.load.mean, np.linalg.solve(A, b), atol=1e-6)
    assert np.allclose(ada.load.cov, np.linalg.inv(A), atol=1e-6)


@pytest.fixture(scope="module", params=["fixed", "progression"])
def learned(request):
    """Three clean histories, with drugs switched blindly or in response to bad scans."""
    out = []
    for seed in range(3):
        s = Scenario(Params(**CLEAN), seed)
        r = RandomDrugs(request.param); run(s, r)
        out.append((s, r.ada))
    return out


def test_marker_effect_intervals_cover(learned):
    z = np.concatenate([((m - true_effects(s)) / sd).ravel()
                        for s, a in learned for m, sd in [a.marker_effects()]])
    assert 0.85 < (np.abs(z) < 1.645).mean() < 0.97
    assert abs(z.mean()) < 0.15


def average_effect_errors(learned, with_growth):
    """Standardized errors in each drug's average effect, alone or added to untreated growth."""
    z = []
    for s, a in learned:
        true = -(s.base_kill + a.a.typical_prevalence * s.target_kill)
        for d in range(a.D):
            v = np.zeros(a.load.n); v[[1, a.S + d * a.B]] = 1; v[0] = with_growth
            t = true[d] + with_growth * s.growth[:, 0].mean()
            z.append((v @ a.load.mean - t) / np.sqrt(v @ a.load.cov @ v))
    return np.array(z)


def test_growth_on_each_drug_unbiased(learned):
    """Everybody here is always on some drug, so only growth-on-drug can be known,
    not the drug's effect against no treatment. Switching on bad scans must not bias it."""
    z = average_effect_errors(learned, with_growth=1)
    assert abs(z.mean()) < 0.45 and z.std() < 1.4


def typical_effect_error(job):
    switch, seed = job
    s = Scenario(Params(**CLEAN), seed)
    r = RandomDrugs(switch, p_none=0.15); run(s, r); a = r.ada
    v = np.zeros(a.load.n); v[1] = 1; v[a.S::a.B] = 1 / a.D
    true = -(s.base_kill + a.a.typical_prevalence * s.target_kill).mean()
    return v @ a.load.mean - true, np.sqrt(v @ a.load.cov @ v), true


@pytest.mark.parametrize("switch", ["fixed", "progression"])
def test_typical_drug_effect_if_some_go_untreated(switch):
    """One reading per history, since drugs within a history share this error. Bias must be
    under a tenth of the effect itself (60 other histories put it at 0.002 or less of 0.04)."""
    with get_context("fork").Pool(8) as pool:
        err, sd, true = np.array(pool.map(typical_effect_error, [(switch, k) for k in range(20)])).T
    assert abs(err.mean()) < 0.1 * abs(true.mean())
    assert (np.abs(err / sd) < 1.645).mean() >= 0.75


def test_finds_the_target_of_good_drugs(learned):
    hits = [np.argmin(a.marker_effects()[0][d]) == s.target[d] for s, a in learned
            for d in np.flatnonzero((s.drug_kind == "good") & (s.drug_month < 40))]
    assert len(hits) and np.mean(hits) >= 0.8


def test_spots_harmful_drugs(learned):
    for s, a in learned:
        rate = a.toxm.mean[::a.M + 1]
        old = s.drug_month < 40
        bad = s.drug_kind == "harmful"
        assert rate[old & bad].min() > np.median(rate[old & ~bad])


def test_one_month_predictions_calibrated(learned):
    for s, a in learned:
        assert 0.85 < a.zz[0] / a.zz[1] < 1.2


@pytest.fixture(scope="module")
def ranked():
    keep = {}
    def watch(ada, obs):
        if obs.month == 60:
            now = np.full((len(obs.ids), 2), -1)
            keep.update(selfish=ada.rank(obs, lam=0), both=ada.rank(obs), obs=obs, ada=ada,
                        sticky=ada.rank(obs, current=ada.rank(obs).top()), similar=ada.similar_future_patients(obs))
    run(Scenario(Params(arrival_months=62, followup_months=1), 0), RandomDrugs(watch=watch))
    return keep


def test_ranking_is_complete_and_sane(ranked):
    r = ranked["both"]
    assert (np.sort(r.order, 1) == np.arange(len(r.options))).all()
    assert np.isfinite(r.score).all() and (r.benefit >= 0).all() and (r.benefit <= 12).all()
    assert (r.info[:, 0] == 0).all()                      # doing nothing teaches nothing about drugs
    assert (ranked["selfish"].info == 0).all()
    assert (ranked["similar"] > 0).all()


def test_little_used_drugs_teach_more(ranked):
    n = np.diag(ranked["ada"].load.XX)[ADA.S::ranked["ada"].B][ranked["obs"].drugs]
    assert np.corrcoef(n, ranked["both"].info[:, 1:].mean(0))[0, 1] < -0.4


def test_switching_cost_keeps_people_put(ranked):
    assert np.array_equal(ranked["sticky"].top(), ranked["both"].top())


def test_new_drug_can_match_best():
    s = Scenario(Params(arrival_months=60, followup_months=1), 0)
    seen = []
    def watch(ada, obs):
        new = np.flatnonzero(s.drug_month == obs.month)
        if obs.month > 20 and len(new):
            avg = ada.load.m0[ada.S::ada.B]
            seen.append(avg[new[0]])
    run(s, RandomDrugs(ada=AdaSettings(new_drug_prior="best"), watch=watch))
    assert seen and max(seen) <= 0 and min(seen) < -0.02


def test_pair_predictions_add_up():
    """A pair's effect is the sum of its drugs' effects, and its variance matches the full formula."""
    got = {}
    def watch(ada, obs):
        if obs.month == 30:
            got["r"] = [ada.predict(obs, np.array(o)) for o in ([[-1, -1]], [[3, -1]], [[4, -1]], [[3, 4]])]
            rows = np.array([ada.pt[i] for i in obs.ids])
            x = np.zeros((len(rows), ada.load.n)); x[:, 0], x[:, 1] = 1, 2
            for d in (3, 4):
                x[:, ada.S + d * ada.B:ada.S + (d + 1) * ada.B] = ada._blocks(rows, ada._centered(obs.markers), np.full(len(rows), d))
            z = x + ada.Mb[rows, 1]
            got["sd"] = np.sqrt(ada.P[rows, 1, 1] + ((z @ ada.load.cov) * z).sum(1))
    run(Scenario(Params(arrival_months=31, followup_months=1), 0), RandomDrugs(watch=watch))
    none, a, b, ab = [r[0][:, 0] for r in got["r"]]
    assert np.allclose(ab - none, (a - none) + (b - none))
    assert np.allclose(got["r"][3][1][:, 0], got["sd"])


def test_survives_everyone_dying():
    """Late in follow-up nobody may be left; learning and ranking must cope."""
    empty = []
    def watch(ada, obs):
        if not len(obs.ids):
            empty.append(ada.rank(obs).order.shape[0])
    p = Params(arrival_months=6, followup_months=40, hazard_a=-1.5)
    run(Scenario(p, 0), RandomDrugs(watch=watch))
    assert empty and set(empty) == {0}


def test_settling_in_reduces_thrashing_but_allows_escape():
    from regimes import GCTA
    from metrics import switching
    s = Scenario(Params(arrival_months=40, followup_months=12), 0)
    loose = switching(run(s, GCTA(ada=AdaSettings(switch_cost=0, settle_cost=0))))
    firm = switching(run(s, GCTA(ada=AdaSettings(switch_cost=0.25, settle_cost=1.0))))
    assert 0 < firm["switches_per_year"] < loose["switches_per_year"]
    assert firm["short_courses"] < loose["short_courses"]


def test_learns_that_starting_a_drug_costs():
    r = RandomDrugs(every=2, p_none=0.15)
    run(Scenario(Params(first_month_effect=0.0, standard_effect=0.3, mediocre_effect=0.3), 0), r)
    assert r.ada.load.mean[2] > 3 * np.sqrt(r.ada.load.cov[2, 2])
