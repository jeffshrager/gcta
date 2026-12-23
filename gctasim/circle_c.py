"""Circle C: when nothing acceptable is on offer, or a patient does much worse than
predicted, study that patient in depth and improvise.

A deep biopsy shows each clone with ALL its markers, including those no routine test
covers. The budget is limited. What is learned goes back to everyone in two ways: the
patient's full markers enter the shared model, and an untested marker that turns out to
matter is proposed as a new routine test."""
from dataclasses import dataclass
import numpy as np


@dataclass
class CircleSettings:
    per_month: int = 2            # biopsies the whole system can afford
    again_after: int = 6          # months before the same patient can be studied again
    hopeless: float = 0.1         # "no acceptable option": the best drug gains less than this (months)
    plan_months: int = 6          # an improvised plan is kept this long unless it fails
    pairs: bool = True            # may an improvised plan combine two drugs?
    gain: float = 0.25            # months an improvised plan must add over the usual advice
    test_effect: float = -0.10    # an untested marker is proposed as a test when a drug's
    test_z: float = 2.0           # effect on it is at least this large and this certain


class Lab:
    """All that a regime may ask of the world beyond routine observation."""

    def __init__(self, world):
        def biopsy(pid):
            size = world.size[pid]
            there = np.isfinite(size)
            world.biopsies.append((pid, world.month))
            return np.exp(size[there] - size[there].max()), world.markers[pid][there].copy()

        def propose_test(marker, delay=6):
            world.assay_month[marker] = min(world.assay_month[marker], world.month + delay)
            world.proposed.append((marker, world.month))
        self.biopsy, self.propose_test = biopsy, propose_test


class CircleC:
    def __init__(self, lab, settings=None):
        self.lab, self.a = lab, settings or CircleSettings()
        self.known, self.studied, self.plan, self.proposed = {}, {}, {}, set()

    def fill_in(self, obs):
        """Add what biopsies showed to the routine markers."""
        mk = obs.markers.copy()
        for n, pid in enumerate(obs.ids):
            if pid in self.known:
                mk[n] = np.where(np.isnan(mk[n]), self.known[pid], mk[n])
        return mk

    def improvise(self, ada, obs, n, share, clones, advice):
        """Try every drug and pair against each clone. Returns the best if it beats the advice."""
        one = [np.array([d]) for d in obs.drugs]
        a = ada.a
        row = ada.pt[obs.ids[n]]
        nothing = np.full((1, 2), -1)
        sub = ada.predict(obs, nothing)[0][n, 0]                  # this patient's untreated growth
        L = ada._load_now(np.array([row]))[0][0]
        xc = clones - a.typical_prevalence
        D, B, S = ada.D, ada.B, ada.S
        W = ada.load.mean[S:S + D * B].reshape(D, B)
        eff = ada.load.mean[1] + W[:, :1] + W[:, 1:-1] @ xc.T + W[:, -1:] * np.log1p(ada.exposure[row, :D])[:, None]
        if a.joint:
            eff = eff + ada.hidden[:, None]
            L = L + ada.hidden_now([obs.ids[n]])[0]
        T = ada.toxm.mean.reshape(D, ada.M + 1)
        tox = -np.log1p(-np.clip(T[:, 0] + T[:, 1:] @ xc[0], 0, .95))
        eff, tox = np.vstack([eff, 0 * eff[:1]]), np.r_[tox, 0]     # last row = no drug
        pairs = [(d, D) for d in obs.drugs] + [(d, e) for i, d in enumerate(obs.drugs) for e in obs.drugs[i + 1:]
                                             if self.a.pairs]
        now = tuple(d if d >= 0 else D for d in advice)
        P = np.array([now, *pairs])
        on = set(ada.course.get(obs.ids[n], ((), 0))[0])
        starts = np.array([sum(d < D and d not in on for d in p) for p in P])
        step = np.exp(sub + eff[P[:, 0]] + eff[P[:, 1]])
        size = np.exp(L + starts * max(ada.load.mean[2], 0))[:, None] * share / share.sum()
        r0, r1, c = ada.risk[0], ada.risk[1], np.exp(ada.risk[2])
        each = np.r_[ada.death_ratio(), 1.0]
        ratio = each[P[:, 0]] * each[P[:, 1]]
        H = life = 0
        for _ in range(a.horizon):
            mid = size * np.sqrt(step)
            H = H + ratio * np.minimum(np.exp(r0) * mid.sum(1) ** r1, 150) + c * (tox[P[:, 0]] + tox[P[:, 1]])
            life = life + np.exp(-H)
            size = np.minimum(size * step, 1e6)
        best = int(np.argmax(life))
        if life[best] > life[0] + self.a.gain:
            return tuple(int(d) if d < D else -1 for d in P[best])
        return None

    def work(self, ada, obs, out, benefit, options, rng, rise, routine):
        """This month's cases. Changes `out` for patients with an improvised plan.
        routine: markers as routine tests show them, without what biopsies added."""
        at = {pid: n for n, pid in enumerate(obs.ids)}
        for pid in [p for p in self.plan if p not in at]:
            del self.plan[pid]
        for pid, (drugs, until, low) in list(self.plan.items()):
            load = obs.load[at[pid]]
            if obs.month >= until or load > low + rise or not np.isin([d for d in drugs if d >= 0], obs.drugs).all():
                del self.plan[pid]
            else:
                self.plan[pid] = (drugs, until, min(low, load))
                out[at[pid]] = drugs
        free = np.array([pid not in self.plan and obs.month - self.studied.get(pid, -99) >= self.a.again_after
                         and obs.load[at[pid]] > -2 for pid in obs.ids], bool)
        worse = np.array([ada.alarm.get(pid, 0) > 0 for pid in obs.ids], bool)
        none = (options < 0).all(1)
        stuck = benefit[:, ~none].max(1) < benefit[:, none].max(1) + self.a.hopeless if len(out) else free
        cases = np.flatnonzero(free & (worse | stuck))
        cases = sorted(cases, key=lambda n: (not worse[n], rng.random()))[:self.a.per_month]
        for n in cases:
            pid = obs.ids[n]
            share, clones = self.lab.biopsy(pid)
            self.studied[pid] = obs.month
            self.known[pid] = clones[share / share.sum() >= 0.10].any(0).astype(float)
            with ada._as_reported():
                plan = self.improvise(ada, obs, n, share, clones.astype(float), out[n])
            if plan is not None:
                self.plan[pid] = (plan, obs.month + self.a.plan_months, obs.load[n])
                out[n] = plan
        if obs.month % 3 == 0 and len(obs.ids):
            untested = np.isnan(routine).all(0)
            m, sd = ada.marker_effects()
            hit = ((m < self.a.test_effect) & (m / sd < -self.a.test_z)).any(0)
            for k in np.flatnonzero(untested & hit):
                if k not in self.proposed:
                    self.proposed.add(k)
                    self.lab.propose_test(k)
        return out
