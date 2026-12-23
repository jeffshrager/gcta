import numpy as np, pytest
from dataclasses import fields
from params import Params
from world import Scenario, World, Observation
from regimes import run, NoTreatment, UsualCare, Oracle
from metrics import mean_survival

P = Params(arrival_months=30, followup_months=36)

def test_same_seed_same_result():
    a, b = [run(Scenario(P, 3), UsualCare()) for _ in range(2)]
    assert np.array_equal(a.death_month, b.death_month) and np.array_equal(a.given, b.given)

def test_run_does_not_change_scenario():
    s, fresh = Scenario(P, 4), Scenario(P, 4)
    run(s, Oracle())
    for k, v in vars(fresh).items():
        if isinstance(v, np.ndarray):
            assert np.array_equal(v, getattr(s, k)), k

def test_observation_holds_no_truth():
    o = World(Scenario(P, 1)).observe()
    for f in fields(Observation):
        assert isinstance(getattr(o, f.name), (int, np.ndarray))
    w = World(Scenario(P, 1)); o = w.observe()
    o.markers[:] = 9; o.tox_event[:] = True
    assert not w.tox_event.any() and w.last_test.dtype == bool

def test_unassayable_markers_hidden():
    s = Scenario(P, 1); o = World(s).observe()
    assert np.isnan(o.markers[:, s.assay_month > 0]).all()

def test_cannot_use_future_drug():
    s = Scenario(P, 1); w = World(s); o = w.observe()
    future = np.flatnonzero(s.drug_month > 0)[0]
    d = np.full((len(o.ids), 2), -1); d[0, 0] = future
    with pytest.raises(AssertionError): w.step(o.ids, d)

def test_drugs_only_matter_when_given():
    """With useless, harmless drugs, every regime gives identical survival."""
    q = Params(arrival_months=30, followup_months=36, standard_effect=0, good_effect=0,
               mediocre_effect=0, tox_mean=0, tox_harmful=0, tox_marker_extra=0, resist_high=.01)
    s = Scenario(q, 2)
    a, b = run(s, NoTreatment()), run(s, UsualCare())
    assert np.array_equal(a.death_month, b.death_month)

def test_oracle_on_top():
    m = np.array([[mean_survival(run(s, r)) for r in (NoTreatment(), UsualCare(), Oracle(pairs=False), Oracle())]
                  for s in (Scenario(P, k) for k in range(4))]).mean(0)
    assert m[3] >= m[2] > m[1] > m[0]

def test_oracle_pruning_changes_nothing():
    s = Scenario(Params(arrival_months=10, followup_months=20), 5)
    a, b = run(s, Oracle(prune=True)), run(s, Oracle(prune=False))
    assert np.array_equal(a.given, b.given) and np.array_equal(a.cumhaz, b.cumhaz)

def test_standard_drugs_wear_off():
    s = Scenario(P, 1); w = World(s)
    for _ in range(12):
        o = w.observe(); d = np.full((len(o.ids), 2), -1); d[:, 0] = 0; w.step(o.ids, d)
    lived = np.flatnonzero((s.arrival == 0) & (w.death_month < 0))
    assert len(lived)
    assert np.allclose(w.std_sens[lived, 0, 0], (1 - P.standard_tolerance) ** 12)
    assert (w.std_sens[lived, 0, 1] == 1).all()

def test_regimes_get_public_settings_only():
    seen = {}
    class Spy(NoTreatment):
        def start(self, params, rng): seen.update(vars(params)); super().start(params, rng)
    run(Scenario(P, 1), Spy())
    assert set(seen) <= set(Params.PUBLIC) and "good_effect" not in seen

def test_some_toxicity_is_permanent():
    s = Scenario(P, 1); w = World(s)
    for m in range(4):
        o = w.observe(); d = np.full((len(o.ids), 2), -1)
        if m < 2: d[:, 0] = 0
        w.step(o.ids, d)
    i = np.flatnonzero((s.arrival == 0) & (w.death_month < 0))
    tox = s.tox[0] + P.tox_marker_extra * s.clone_markers[i, 0, s.tox_marker[0]]
    assert len(i) and np.allclose(w.damage[i], 2 * P.tox_lasting * tox) and (w.last_tox[i] == 0).all()

def test_first_month_is_weaker():
    q = Params(arrival_months=30, followup_months=36, first_month_effect=0.0, tox_mean=0, tox_marker_extra=0)
    s = Scenario(q, 1); w, idle = World(s), World(s)
    for m in range(2):
        for x, drug in ((w, 0), (idle, -1)):
            o = x.observe(); d = np.full((len(o.ids), 2), -1); d[:, 0] = drug; x.step(o.ids, d)
        i = np.flatnonzero((s.arrival == 0) & np.isfinite(s.clone_size[:, 0]))
        same = np.allclose(w.size[i, 0], idle.size[i, 0])
        assert same if m == 0 else not same

def test_disease_is_locked():
    """The defaults were fixed before regimes were compared, so the world can't be tuned
    until one wins. Vary parameters in sweeps (Params(x=...)), not here."""
    import json, pathlib
    locked = json.loads((pathlib.Path(__file__).parents[1] / "locked.json").read_text())
    assert Params().asdict() == locked["params"]
