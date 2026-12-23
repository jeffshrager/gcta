"""Clinical trials as usual, and their adaptive cousin.

Patients start on standard care. Once their cancer has progressed on a standard drug
they may join a trial, where the new drug REPLACES standard care:
  Phase 1    a few patients, watched for toxicity
  Phase 2/3  randomized against the next standard treatment (or supportive care if none
             is left); the endpoint is progression or death
Success means approval: any matching patient can then have the drug in ordinary care.
If the claimed target can be tested for, only patients who have it are enrolled and treated."""
from dataclasses import dataclass, replace
import numpy as np
from ada import ADA
from regimes import Regime


@dataclass
class TrialSettings:
    """Typical figures, set before any results were seen."""
    phase1_n: int = 15
    phase1_months: int = 3
    max_tox_rate: float = 0.33       # toxicity events per patient-month
    hazard_ratio: float = 0.6        # the effect phase 2/3 is sized to detect ...
    power_z: float = 1.96 + 0.8416   # ... with 80% power at one-sided 2.5%
    max_n: int = 150
    max_months: int = 48
    endpoint: str = "progression"    # or "survival": wait for deaths, and follow patients to the end
    max_running: int = 3             # phase 2/3 trials open at once
    interim_z: float = 2.96          # O'Brien-Fleming: stop early for success at half the events
    final_z: float = 1.97
    # adaptive trial
    control_share: float = 0.25      # at least this share is randomized to control
    min_treated: int = 20
    win: float = 0.975               # probability of beating standard drugs needed to succeed; gives
                                     # the same false-approval rate as the RCT (about 2%) on useless drugs
    lose: float = 0.05

    @property
    def events(self):
        return int(np.ceil(4 * self.power_z ** 2 / np.log(self.hazard_ratio) ** 2))


class Trial:
    def __init__(self, drug, month, marker):
        self.drug, self.marker, self.phase, self.opened = drug, marker, 1, month
        self.new_phase(1, month)

    def new_phase(self, phase, month):
        self.phase, self.opened = phase, month
        self.arm, self.began, self.ended, self.event = {}, {}, {}, {}    # nobody joins twice
        self.tox = self.tox_months = 0
        self.looked = False

    def end(self, pid, month, event):
        if pid in self.arm and pid not in self.ended:
            self.ended[pid], self.event[pid] = month, event

    def times(self, month):
        ids = list(self.arm)
        return (np.array([self.arm[i] for i in ids], int),
                np.array([self.ended.get(i, month) - self.began[i] for i in ids], int),
                np.array([self.event.get(i, False) for i in ids], bool))


def logrank(arm, time, event):
    """z > 0 means the treated (arm 1) do better."""
    diff = var = 0.0
    for t in np.unique(time[event]):
        risk = time >= t
        n, n1 = risk.sum(), (risk & (arm == 1)).sum()
        now = event & (time == t)
        d, d1 = now.sum(), (now & (arm == 1)).sum()
        diff += d * n1 / n - d1
        if n > 1:
            var += d * (n1 / n) * (1 - n1 / n) * (n - d) / (n - 1)
    return diff / np.sqrt(var) if var > 0 else 0.0


class RCT(Regime):
    name = "Randomized trials"

    def __init__(self, settings=None):
        self.t = settings or TrialSettings()

    def start(self, params, rng):
        super().start(params, rng)
        self.pt = {}                    # id -> dict(drug, nadir, tried, failed, trial)
        self.queue, self.trials, self.known = [], [], 0
        self.approved, self.log = {}, []            # drug -> label marker (-1 = anyone)

    # ---------------------------------------------------------------- ordinary care
    def care(self, st, mk, obs):
        """The next approved treatment: newest matching approved drug, then untried standard drugs."""
        for d in sorted(self.approved, reverse=True):
            if d not in st["tried"] and (self.approved[d] < 0 or mk[self.approved[d]] == 1):
                return d
        left = [d for d in obs.standard if d not in st["tried"]]
        return self.rng.choice(left) if left else -1

    # ---------------------------------------------------------------- running trials
    def matches(self, tr, pid, st, mk):
        return pid not in tr.arm and tr.drug not in st["tried"] and (tr.marker < 0 or mk[tr.marker] == 1)

    def open_trials(self, obs):
        for d in range(self.known, len(obs.drugs)):
            if d not in obs.standard:
                self.queue.append(d)
        self.known = len(obs.drugs)
        testable = ~np.isnan(obs.markers).any(0) if len(obs.ids) else np.zeros(self.p.n_markers, bool)
        while self.queue and len(obs.ids) and len(self.trials) < self.t.max_running + 1:
            d = self.queue.pop(0)
            m = obs.claimed[d]
            self.trials.append(Trial(d, obs.month, m if m >= 0 and testable[m] else -1))

    def enroll(self, n, pid, st, mk, obs):
        """Returns the drug to give, or None if no trial takes this patient."""
        if self.people and self.people.refuses_trials(pid):
            return None
        fit = [tr for tr in self.trials if self.matches(tr, pid, st, mk)]
        first = [tr for tr in fit if tr.phase == 1 and len(tr.arm) < self.t.phase1_n]
        later = [tr for tr in fit if tr.phase == 2 and len(tr.arm) < self.t.max_n]
        if first:
            tr, arm = first[0], 1
        elif later:
            tr, arm = self.assign(n, later, obs)
        else:
            return None
        tr.arm[pid], tr.began[pid] = arm, obs.month
        st["trial"] = tr
        return tr.drug if arm else self.care(st, mk, obs)

    def assign(self, n, trials, obs):
        return trials[self.rng.integers(len(trials))], int(self.rng.random() < 0.5)

    def verdict(self, tr, month):
        """True = approve, False = drop, None = carry on."""
        arm, time, event = tr.times(month)
        full = event.sum() >= self.t.events
        over = month - tr.opened >= self.t.max_months or \
            (len(arm) >= self.t.max_n and len(tr.ended) == len(arm))
        if not (full or over) and (tr.looked or event.sum() < self.t.events / 2):
            return None
        z = logrank(arm, time, event)
        if full or over:
            return bool(z > self.t.final_z)
        tr.looked = True
        return True if z > self.t.interim_z else False if z < 0 else None

    def review(self, month):
        for tr in list(self.trials):
            if tr.phase == 1:
                done = [p for p in tr.arm if p in tr.ended or month - tr.began[p] >= self.t.phase1_months]
                stuck = month - tr.opened >= self.t.max_months
                if len(done) < self.t.phase1_n and not stuck:
                    continue
                if stuck or tr.tox > self.t.max_tox_rate * tr.tox_months:
                    self.close(tr, False, month)
                else:
                    tr.new_phase(2, month)
            else:
                v = self.verdict(tr, month)
                if v is not None:
                    self.close(tr, v, month)

    def close(self, tr, success, month):
        self.trials.remove(tr)
        self.log.append(dict(drug=tr.drug, phase=tr.phase, approved=success, month=month,
                             label=tr.marker, enrolled=len(tr.arm)))
        if success:
            self.approved[tr.drug] = tr.marker

    # ---------------------------------------------------------------- each month
    def observe_trials(self, obs):
        pass

    def decide(self, obs):
        out = self.blank(obs)
        for pid in obs.died:
            st = self.pt.get(pid)
            if st and st["trial"]:
                st["trial"].end(pid, obs.month, True)
            if self.t.endpoint == "survival":
                for tr in self.trials:                      # deaths count even after treatment has changed
                    tr.end(pid, obs.month, True)
        self.observe_trials(obs)
        progressed = set()
        for n, pid in enumerate(obs.ids):
            st, load = self.pt.get(pid), obs.load[n]
            if st is None:
                self.pt[pid] = dict(drug=None, nadir=load, tried=set(), failed=False, trial=None)
                continue
            tr = st["trial"]
            if tr and tr.phase == 1 and pid in tr.arm and obs.month - tr.began[pid] <= self.t.phase1_months:
                tr.tox += obs.tox_event[n]; tr.tox_months += 1
            if tr and self.people and self.people.drops_out(pid, obs.month, tr.arm.get(pid, 1)):
                if self.t.endpoint == "progression" or tr.phase == 1:
                    tr.end(pid, obs.month, False)           # counted up to now, then lost to the trial
                self.leave(pid, st)
                progressed.add(pid)
                tr = None
            st["nadir"] = min(st["nadir"], load)
            if load > st["nadir"] + self.p.progression_rise:
                progressed.add(pid)
                st["failed"] |= st["drug"] in obs.standard
                if tr:
                    if self.t.endpoint == "progression" or tr.phase == 1:
                        tr.end(pid, obs.month, True)
                    self.leave(pid, st)
        self.review(obs.month)
        self.open_trials(obs)
        for n in self.rng.permutation(len(obs.ids)):
            pid = obs.ids[n]
            st, mk = self.pt[pid], obs.markers[n]
            if st["drug"] is None or pid in progressed or (st["drug"] == -1 and not st["trial"]):
                drug = self.enroll(n, pid, st, mk, obs) if st["failed"] else None
                if drug is None:
                    drug = self.care(st, mk, obs)
                # both arms of a trial start from a fresh baseline scan
                if drug != st["drug"] or pid in progressed or st["trial"]:
                    st["nadir"] = obs.load[n]
                st["drug"] = drug
                if drug >= 0:
                    st["tried"].add(drug)
            out[n, 0] = st["drug"]
        self.record(obs, out)
        return out

    def available(self, obs):
        return np.array([*obs.standard, *sorted(self.approved)], int)

    def protected(self):
        return {pid for pid, st in self.pt.items() if st["trial"]}

    def given(self, obs, drugs, reasons):
        for n, pid in enumerate(obs.ids):
            st, d = self.pt[pid], drugs[n, 0]
            if d != st["drug"]:
                st["drug"], st["nadir"] = d, obs.load[n]
                if d >= 0:
                    st["tried"].add(d)

    def leave(self, pid, st):
        st["trial"] = None

    def record(self, obs, out):
        pass


class AdaptiveTrial(RCT):
    """The same pipeline, except that GCTA's own model, fed by trial patients only, steers
    each patient toward the arm that looks best for them and decides when a drug has won."""
    name = "Adaptive trials"

    def __init__(self, settings=None, ada=None):
        super().__init__(settings)
        self.settings = ada

    def start(self, params, rng):
        super().start(params, rng)
        self.ada, self.recent = ADA(params, self.settings), []

    def part(self, obs, rows):
        return replace(obs, ids=obs.ids[rows], age=obs.age[rows], markers=obs.markers[rows],
                       load=obs.load[rows], ps=obs.ps[rows], tox_event=obs.tox_event[rows])

    def observe_trials(self, obs):
        rows = [n for n, pid in enumerate(obs.ids) if pid in self.pt and self.pt[pid]["trial"]]
        self.standard = obs.standard
        self.ada.learn(self.part(obs, rows))
        if self.watch:
            self.watch(self.ada, obs.month)

    def leave(self, pid, st):
        super().leave(pid, st)
        self.ada.forget(pid)

    def record(self, obs, out):
        rows = [n for n, pid in enumerate(obs.ids) if self.pt[pid]["trial"]]
        sub = self.part(obs, rows)
        self.ada._admit(sub)
        self.ada.decided(sub, out[rows])

    def assign(self, n, trials, obs):
        if self.rng.random() < self.t.control_share:
            return trials[self.rng.integers(len(trials))], 0
        V = self.ada.versus([tr.drug for tr in trials], obs.markers[n], obs.standard)[:, 0]
        m, C = V @ self.ada.load.mean, V @ self.ada.load.cov @ V.T
        draw = self.rng.multivariate_normal(m, C)   # Thompson sampling; control counts as 0
        k = int(np.argmin(draw))
        return trials[k], int(draw[k] < 0)

    def verdict(self, tr, month):
        treated = [p for p, a in tr.arm.items() if a]
        over = month - tr.opened >= self.t.max_months or len(tr.arm) >= self.t.max_n
        if len(treated) < self.t.min_treated and not over:
            return None
        if not treated:
            return False
        mk = np.array([self.ada.seen_at[p] for p in treated if p in self.ada.seen_at])
        v = self.ada.versus([tr.drug], mk, self.standard)[0].mean(0)
        m, sd = v @ self.ada.load.mean, np.sqrt(v @ self.ada.load.cov @ v)
        from scipy.stats import norm
        p = norm.cdf(-m / sd)
        if p > self.t.win:
            return True
        return False if over or p < self.t.lose else None


class WatchedRCT(AdaptiveTrial):
    """The standard trial exactly, with GCTA's model looking on so that what its data show
    can be measured. The model has no say."""
    name = RCT.name
    assign, verdict = RCT.assign, RCT.verdict


class SharedControl:
    """A control patient on the platform, who counts in every comparison they were eligible for."""
    phase = 2

    def __init__(self, trials, pid, month):
        self.trials, self.arm = trials, {pid: 0}
        for tr in trials:
            tr.arm[pid], tr.began[pid] = 0, month

    def end(self, pid, month, event):
        for tr in self.trials:
            tr.end(pid, month, event)


class PlatformTrial(WatchedRCT):
    """One standing trial with a shared control group. A patient is randomized among control and
    every open drug they are eligible for. With k drugs, control gets sqrt(k) shares to each
    drug's one, since it serves k comparisons. Each drug is compared only with controls who could
    have been given it at the time. Six drugs, of any phase, can be under test at once, against four
    in separate trials: sharing the controls keeps the number of arms about the same."""
    name = "Platform trials"

    def __init__(self, settings=None):
        super().__init__(replace(settings or TrialSettings(), max_running=5))

    def enroll(self, n, pid, st, mk, obs):
        if self.people and self.people.refuses_trials(pid):
            return None
        fit = [tr for tr in self.trials if self.matches(tr, pid, st, mk)]
        first = [tr for tr in fit if tr.phase == 1 and len(tr.arm) < self.t.phase1_n]
        later = [tr for tr in fit if tr.phase == 2 and len(tr.arm) < self.t.max_n]
        if not first and later:
            k = len(later)
            pick = int(self.rng.random() * (k + np.sqrt(k)))
            if pick >= k:
                st["trial"] = SharedControl(later, pid, obs.month)
                return self.care(st, mk, obs)
            first = [later[pick]]
        if not first:
            return None
        tr = first[0]
        tr.arm[pid], tr.began[pid] = 1, obs.month
        st["trial"] = tr
        return tr.drug
