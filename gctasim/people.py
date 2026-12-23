"""Doctors and patients, who do not always do as they are told.

Doctors sense two things no regime is given: how frail a patient is, and how aggressive
the tumor is. They keep some frail patients off new drugs, and push some patients with
aggressive tumors onto the newest ones. The second is real confounding: fast-growing
tumors pile up on new drugs and make them look worse than they are. Some patients
also simply choose something else. Reasons are recorded only some of the time.

In trials all this happens BEFORE randomization, as refusal to enroll. Patients in a trial
then keep to their arm, but some drop out, and not at random: controls who wanted the new
drug leave more often, and so do frail patients who are on it."""
from dataclasses import dataclass
import numpy as np


@dataclass
class PeopleSettings:
    hunch: float = 0.5          # chance a doctor acts on frailty or aggressiveness when it is marked
    marked: float = 1.0         # how many sd from average counts as marked
    sense_noise: float = 0.5    # doctors' error in sensing them, in sd
    whim: float = 0.10          # chance of choosing something else for no medical reason
    reason_given: float = 0.5   # chance that the reason for an override is recorded
    hold_months: int = 3        # an override is kept at least this long
    dropout: float = 0.01       # monthly chance of leaving a trial ...
    dropout_more: float = 2.0   # ... times this for controls, and for frail patients on the new drug


class People:
    def __init__(self, scenario, settings=None):
        s, self.a = scenario, settings or PeopleSettings()
        r, N = np.random.default_rng([s.seed, 999]), s.n_patients
        self.s = s
        sense = lambda x: (x - x.mean()) / x.std() + r.normal(0, self.a.sense_noise, N)
        self.frail = sense(s.frailty) > self.a.marked
        main = np.where(np.isfinite(s.clone_size), s.clone_size, -99).argmax(1)
        self.aggressive = sense(np.log(s.growth[np.arange(N), main])) > self.a.marked
        self.u = r.random((N, s.months + 1, 3))
        self.u_refuse = r.random((N, 2))
        self.hold, self.overrides = {}, 0

    def refuses_trials(self, pid):
        u = self.u_refuse[pid]
        return (self.frail[pid] and u[0] < self.a.hunch) or u[1] < self.a.whim

    def drops_out(self, pid, month, treated):
        more = self.frail[pid] if treated else True
        rate = self.a.dropout * (self.a.dropout_more if more else 1)
        return self.u[pid, month - self.s.arrival[pid], 0] < rate

    def choose(self, obs, was, advice, available, protected=()):
        """What patients actually take. Returns drugs and {patient: recorded reason}."""
        out, reasons = np.array(advice), {}
        new = [d for d in available if d not in obs.standard]
        for n, pid in enumerate(obs.ids):
            if pid in protected:
                self.hold.pop(pid, None)
                continue
            if pid in self.hold:
                drug, until = self.hold[pid]
                if obs.month < until and drug in available:
                    out[n] = [drug] + [-1] * (out.shape[1] - 1)
                    continue
                del self.hold[pid]
            if (np.sort(advice[n]) == np.sort(was[n])).all():
                continue                                      # nothing new was proposed
            u, pick, pool, why = self.u[pid, obs.age[n]], None, [], None
            if self.frail[pid] and not np.isin(advice[n], [-1, *obs.standard]).all() and u[0] < self.a.hunch:
                pool, why = list(obs.standard), "frail"
            elif self.aggressive[pid] and new and u[0] < self.a.hunch:
                pool, why = new[-3:], "aggressive"
            elif u[0] > 1 - self.a.whim:
                pool, why = list(available), "preference"
            if not pool:
                continue
            drug = pool[int(u[1] * len(pool))]
            if drug in advice[n]:
                continue
            out[n] = [drug] + [-1] * (out.shape[1] - 1)
            self.hold[pid] = (drug, obs.month + self.a.hold_months)
            self.overrides += 1
            if u[2] < self.a.reason_given:
                reasons[pid] = why
        return out, reasons
