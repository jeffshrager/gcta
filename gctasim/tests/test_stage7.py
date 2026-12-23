import numpy as np
from params import Params, Twists
from world import Scenario
from regimes import run, GCTA
from ada import AdaSettings, ADA

FULL = dict(lam=0, surprise=True, circle_c=True, pairs=False)


def test_hidden_growth_recovered_from_planted_deaths():
    a = ADA(Params().public(), AdaSettings(joint=True)); a._grow(np.array([-1, 0, 1, 2]))
    r = np.random.default_rng(0); n = 6000
    truth = np.array([0, 0, 0.25, 0]); d = r.integers(0, 4, n); m = r.integers(1, 9, n); L = r.normal(0, .7, n)
    h = np.exp(-4 + L + truth[d] * (m - .5))
    died = r.random(n) < 1 - np.exp(-h)
    for _ in range(5):
        a._fit_hidden(L, np.zeros(n), died, (d[:, None] == np.arange(4)) * (m - .5)[:, None])
    assert abs(a.hidden[2] - .25) < .08 and np.abs(np.delete(a.hidden, 2)).max() < .06


def test_joint_model_tells_mirages_from_honest_drugs():
    s = Scenario(Params(), 1, Twists(p_mirage=0.4))
    g = GCTA(**FULL, ada=AdaSettings(joint=True)); run(s, g)
    fake, used = s.drug_kind == "mirage", g.ada.expected > 2
    print(g.ada.hidden[fake & used].round(2), g.ada.hidden[~fake & used].round(2), g.ada.hidden_sd)
    assert g.ada.hidden[fake & used].mean() > g.ada.hidden[~fake & used].mean() + .05


def test_correction_shrinks_when_scans_are_honest():
    out = {}
    for p in (0.0, 0.4):
        g = GCTA(**FULL, ada=AdaSettings(joint=True)); run(Scenario(Params(), 2, Twists(p_mirage=p)), g)
        out[p] = g.ada.hidden_sd
    print(out)
    assert out[0.0] < 0.6 * out[0.4]
