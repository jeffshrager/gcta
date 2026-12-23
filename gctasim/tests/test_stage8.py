import numpy as np, pytest
from multiprocessing import get_context
from params import Params, Twists
from world import Scenario, World
from regimes import run
from trials import PlatformTrial, TrialSettings, SharedControl

SURV = dict(endpoint="survival", max_months=60)


def null(job):
    end, seed = job
    p = Params(standard_effect=0, good_effect=0, mediocre_effect=0, p_harmful=0, resist_high=0.01)
    r = PlatformTrial(TrialSettings(**(SURV if end == "survival" else {}))); run(Scenario(p, seed), r)
    return [x["approved"] for x in r.log if x["phase"] == 2]


@pytest.mark.parametrize("end", ["progression", "survival"])
def test_useless_drugs_rarely_approved(end):
    with get_context("fork").Pool(4) as pool:
        a = np.concatenate(pool.map(null, [(end, k) for k in range(16)]))
    print(end, "false approvals", a.mean(), "of", len(a))
    assert len(a) > 40 and a.mean() <= 0.06


def test_controls_are_shared_and_eligible():
    shared, sizes = [], []

    class Checked(PlatformTrial):
        def enroll(self, n, pid, st, mk, obs):
            got = super().enroll(n, pid, st, mk, obs)
            if isinstance(st["trial"], SharedControl) and pid not in shared:
                shared.append(pid); sizes.append(len(st["trial"].trials))
                for tr in st["trial"].trials:
                    assert tr.phase == 2 and tr.arm[pid] == 0 and tr.drug not in st["tried"] - {got}
                    assert tr.marker < 0 or mk[tr.marker] == 1
                assert got not in [tr.drug for tr in st["trial"].trials]
            return got

        def close(self, tr, success, month):
            _, time, _ = tr.times(month)
            assert not len(time) or time.min() >= 0
            super().close(tr, success, month)
    run(Scenario(Params(), 3), Checked())
    assert len(shared) > 20 and max(sizes) > 1


def test_targeted_mirage_fools_only_carriers():
    p = Params(arrival_months=50, followup_months=12)
    s = Scenario(p, 1, Twists(p_mirage=1.0, mirage_targeted=True))
    d = np.flatnonzero((s.drug_kind == "mirage") & (s.drug_month == 0))[0]
    w = World(s); o = w.observe()
    g = np.full((len(o.ids), 2), -1); g[:, 0] = d
    w.step(o.ids, g)
    main = w.markers[o.ids, w.size[o.ids].argmax(1)][:, s.target[d]]
    assert np.array_equal(w.mask[o.ids] > 0, main) and main.any() and not main.all()
