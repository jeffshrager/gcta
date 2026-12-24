"""Decision rules. A regime sees Observations only. The one exception is
Oracle, which is handed the World because knowing the truth is its job."""
from dataclasses import replace as _replace
import numpy as np


def run(scenario, regime, judge=False, people=None):
    """judge=True also records, for every move from a standard drug to a new one,
    whether the new drug was truly better for that patient (world.moves).
    people: a People object if advice can be overridden; otherwise everyone complies."""
    from world import World
    w = World(scenario)
    w.moves = []
    if isinstance(regime, Oracle):
        regime.world = w
    if regime.wants_lab:
        from circle_c import Lab
        regime.lab = Lab(w)
    regime.people = people
    regime.start(scenario.params.public(), np.random.default_rng([scenario.seed, 12345]))
    for _ in range(scenario.months):
        obs = w.observe()
        drugs, reasons = regime.decide(obs), {}
        if people:
            was = w.given[w.month - 1, obs.ids] if w.month else np.full(drugs.shape, -1)
            drugs, reasons = people.choose(obs, was, drugs, regime.available(obs), regime.protected())
        regime.given(obs, drugs, reasons)
        if judge and w.month:
            judge_moves(w, obs.ids, drugs)
        w.step(obs.ids, drugs)
    return w


def judge_moves(w, ids, drugs):
    was, now = w.given[w.month - 1, ids], np.asarray(drugs)
    S, D = w.s.params.n_standard_drugs, w.s.n_drugs
    rows = np.flatnonzero((was[:, 0] >= 0) & (was < S).all(1) & (now >= S).any(1))
    if len(rows):
        cost = Oracle().true_cost(w, ids)
        new = cost(rows, now[rows, 0] % (D + 1), now[rows, 1] % (D + 1))
        old = cost(rows, was[rows, 0] % (D + 1), was[rows, 1] % (D + 1))
        w.moves += list(new < old)


class Regime:
    name = "?"
    wants_lab = False
    watch = None        # optional onlooker, called with (ada, month) after each month's learning

    def start(self, params, rng):
        self.p, self.rng = params, rng

    def decide(self, obs):
        raise NotImplementedError

    def available(self, obs):
        """What a patient going against advice could get."""
        return obs.standard

    def protected(self):
        """Patients bound by a trial."""
        return ()

    def given(self, obs, drugs, reasons):
        """Told what patients actually took."""

    def blank(self, obs):
        return np.full((len(obs.ids), self.p.max_drugs_at_once), -1)


class NoTreatment(Regime):
    name = "No treatment"

    def decide(self, obs):
        return self.blank(obs)


class UsualCare(Regime):
    """Standard drugs in random order; switch on progression; then supportive care."""
    name = "Usual care"

    def start(self, params, rng):
        super().start(params, rng)
        self.state = {}                      # id -> [remaining drugs, nadir]

    def decide(self, obs):
        out = self.blank(obs)
        for n, pid in enumerate(obs.ids):
            load = obs.load[n]
            if pid not in self.state:
                self.state[pid] = [list(self.rng.permutation(obs.standard)), load]
            st = self.state[pid]
            st[1] = min(st[1], load)
            if st[0] and load > st[1] + self.p.progression_rise:
                st[0].pop(0)
                st[1] = load
            if st[0]:
                out[n, 0] = st[0][0]
        return out

    def given(self, obs, drugs, reasons):
        for n, pid in enumerate(obs.ids):
            left, d = self.state[pid][0], drugs[n, 0]
            if d >= 0 and (not left or left[0] != d):
                self.state[pid] = [[d] + [x for x in left if x != d], obs.load[n]]


class RandomDrugs(Regime):
    """Any drug at random. Used to test learning, not as a contender.
    switch="fixed": redrawn every `every` months regardless of outcome (unconfounded).
    switch="progression": redrawn when the scan looks worse, as doctors do."""
    name = "Random drugs"

    def __init__(self, switch="fixed", every=4, p_none=0.0, ada=None, watch=None):
        self.switch, self.every, self.p_none = switch, every, p_none
        self.settings, self.watch = ada, watch

    def start(self, params, rng):
        super().start(params, rng)
        from ada import ADA
        self.ada, self.state = ADA(params, self.settings), {}

    def decide(self, obs):
        self.ada.learn(obs)
        if self.watch:
            self.watch(self.ada, obs)
        out = self.blank(obs)
        for n, pid in enumerate(obs.ids):
            load = obs.load[n]
            st = self.state.get(pid)
            change = st is None or (obs.age[n] % self.every == 0 if self.switch == "fixed"
                                    else load > st[1] + self.p.progression_rise)
            if change:
                none = self.p_none and self.rng.random() < self.p_none
                st = [-1 if none else self.rng.choice(obs.drugs), load]
            else:
                st = [st[0], min(st[1], load)]
            self.state[pid] = st
            out[n, 0] = st[0]
        self.ada.decided(obs, out)
        return out


class GCTA(Regime):
    """Every patient, every drug, ranked from everyone's data. The ladder:
    redecide=False   choose at diagnosis, then again only on progression
    lam=0            ignore what a choice would teach
    randomize=True   when a new choice is a close call, pick among the close options at random
    surprise=True    react when a patient departs from what was predicted
    circle_c=True    study some patients in depth, improvise, and share what is learned
    equipoise=x      when a new choice is needed and several options are within x months of the best,
                     take the one that teaches most (teach="value": whose lesson is worth most to later patients)
    weigh=w          when a new choice is needed, add w times that worth to each option's score
    safety_stop=True once a drug is confidently harmful, nobody can get it, even by override
    after_soc=True   equal access with trials: new drugs only after progressing on a standard one"""

    def __init__(self, name="GCTA", redecide=True, lam=None, randomize=False, close=0.25, ada=None,
                 surprise=False, circle_c=False, after_soc=False, pairs=True,
                 safety_stop=False, equipoise=None, teach="info", weigh=0.0):
        self.name, self.redecide, self.lam = name, redecide, lam
        self.randomize, self.close, self.settings = randomize, close, ada
        self.surprise, self.wants_lab, self.after_soc = surprise, circle_c, after_soc
        self.pairs, self.safety_stop, self.equipoise = pairs, safety_stop, equipoise
        self.teach, self.weigh = teach, weigh
        self.choices = self.open_choices = self.changed = 0      # new choices; those in equipoise; those information decided

    def start(self, params, rng):
        super().start(params, rng)
        from ada import ADA
        self.ada, self.now, self.nadir = ADA(params, self.settings), {}, {}
        self.ada.react = self.surprise
        self.failed, self.course_low, self.stopped = set(), {}, set()
        if self.wants_lab:
            from circle_c import CircleC, CircleSettings
            self.circle = CircleC(self.lab, CircleSettings(pairs=self.pairs))

    def available(self, obs):
        if self.after_soc:
            return obs.standard
        return np.array([d for d in obs.drugs if d not in self.stopped], int)

    def note_failures(self, obs):
        for n, pid in enumerate(obs.ids):
            low = self.course_low.get(pid, np.inf)
            if obs.load[n] > low + self.p.progression_rise and set(self.now[pid]) & set(obs.standard):
                self.failed.add(pid)
            self.course_low[pid] = min(low, obs.load[n])

    def decide(self, obs):
        if self.wants_lab:
            from dataclasses import replace
            routine, obs = obs, replace(obs, markers=self.circle.fill_in(obs))
        self.seen = obs                                    # before any drug is withdrawn
        self.ada.learn(obs)
        if self.watch:
            self.watch(self.ada, obs.month)
        new = (-2,) * self.p.max_drugs_at_once              # a first treatment is not a switch
        current = np.array([self.now.get(i, new) for i in obs.ids]).reshape(-1, len(new))
        allowed = None
        if self.after_soc:
            self.note_failures(obs)
            allowed = np.array([i in self.failed for i in obs.ids], bool)
        if self.safety_stop:
            self.stopped |= self.ada.too_toxic(obs.standard)
            obs = _replace(obs, drugs=self.available(obs))
        rk = self.ada.rank(obs, current=current, lam=self.lam, new_drugs_for=allowed)
        out = rk.top()
        if self.randomize and len(out):
            best = np.take_along_axis(rk.score, rk.order[:, :1], 1)
            near = rk.score >= best - self.close
            pick = rk.options[(self.rng.random(near.shape) * near).argmax(1)]
            moving = (out != current).any(1)
            out = np.where(moving[:, None], pick, out)
        if (self.equipoise is not None or self.weigh) and len(out):
            best = np.take_along_axis(rk.score, rk.order[:, :1], 1)
            near = rk.score >= best - (np.inf if self.equipoise is None else self.equipoise)
            near &= np.isfinite(rk.score)
            worth = self.ada.predict(obs, rk.options)[3] if self.teach == "info" and not self.weigh else \
                self.ada.value_of_information(obs, rk.options, rk.benefit)
            if self.weigh:
                worth = rk.score + self.weigh * worth
            k = np.where(near, worth, -np.inf).argmax(1)
            moving = (out != current).any(1)
            self.choices += moving.sum()
            self.open_choices += (moving & (near.sum(1) > 1)).sum()
            self.changed += (moving & (k != rk.order[:, 0])).sum()
            out = np.where(moving[:, None], rk.options[k], out)
        if not self.redecide:
            for n, pid in enumerate(obs.ids):
                low = self.nadir.get(pid, np.inf)
                if pid in self.now and obs.load[n] <= low + self.p.progression_rise:
                    out[n] = [d if d not in self.stopped else -1 for d in self.now[pid]]
                    self.nadir[pid] = min(low, obs.load[n])
                else:
                    self.nadir[pid] = obs.load[n]
        if self.wants_lab:
            out = self.circle.work(self.ada, obs, out, rk.benefit, rk.options, self.rng, self.p.progression_rise,
                                   routine.markers)
        return out

    def given(self, obs, drugs, reasons):
        self.ada.decided(self.seen, drugs)
        for pid, d in zip(obs.ids, drugs):
            if self.now.get(pid) != tuple(d):
                self.course_low[pid] = obs.load[list(obs.ids).index(pid)] if self.after_soc else np.inf
        self.now = {i: tuple(d) for i, d in zip(obs.ids, drugs)}
        for pid, why in reasons.items():
            if why == "aggressive":
                self.ada.hint_fast_growth(pid)


class Oracle(Regime):
    """Each month, tries every option on the true tumor for `horizon` months
    (expected escape included) and takes the one with the least total hazard.

    Options that cannot win are skipped: a toxic drug that kills none of a
    patient's clones, and any drug once no tumor is left."""

    def __init__(self, pairs=True, horizon=12, prune=True):
        self.pairs, self.horizon, self.prune = pairs, horizon, prune
        self.name = "Oracle" if pairs else "Oracle, one drug at a time"

    def true_cost(self, w, i):
        """Returns cost(rows, a, b): the true hazard ahead for patients i[rows] on drugs a and b,
        where drug number D means none. Also leaves the kill and toxicity tables on self."""
        s, p = w.s, w.s.params
        D = s.n_drugs
        size, mk, g = w.size[i], w.markers[i], w.growth[i]
        # Per patient, drug and clone. The extra last drug means "no drug".
        hit = np.stack([s.hits(mk, np.full(mk.shape[:2], d)) for d in range(D)], 1)
        pad = lambda x: np.concatenate([x, np.zeros_like(x[:, :1])], 1)
        HK = pad(s.target_kill[None, :, None] * hit)
        B = np.zeros(hit.shape)                            # standard drugs, which fade with use
        B[:, :p.n_standard_drugs] = (s.base_kill[:p.n_standard_drugs] * w.std_sens[i]).transpose(0, 2, 1)
        B = pad(B)
        K = HK + B
        E = pad(s.resist[None, :, None] * hit)
        T = pad(s.tox + p.tox_marker_extra * mk[:, 0][:, s.tox_marker])
        start = np.ones((len(i), D + 1))                   # first month at reduced strength
        for d in w.existing_drugs():
            start[~w.continuing(i, np.full(len(i), d)), d] = p.first_month_effect
        late = (1 - start)[:, :, None] * K                 # kill missed while a drug takes hold
        self.world, self.K, self.T = w, K, T
        return lambda r, a, b: self.cost(size[r], late[r, a] + late[r, b], g[r], HK[r, a] + HK[r, b],
                                         B[r, a] + B[r, b], T[r, a] + T[r, b],
                                         E[r, a], E[r, b], HK[r, a], HK[r, b])

    def decide(self, obs):
        w, out, i, D = self.world, self.blank(obs), obs.ids, self.world.s.n_drugs
        if not len(i):
            return out
        cost = self.true_cost(w, i)
        there = np.isfinite(w.size[i])
        ok = np.zeros((len(i), D), bool)
        ok[:, obs.drugs] = True
        if self.prune:
            ok &= ((self.K[:, :D] > 0) & there[:, None]).any(-1) | (self.T[:, :D] <= 0)
            ok &= there.any(1)[:, None]
        # Every (patient, option) as one row; "no drug" first so that it wins ties
        opts = [(np.arange(len(i)), np.full(len(i), D), np.full(len(i), D))]
        r, a = np.nonzero(ok)
        opts.append((r, a, np.full(len(r), D)))
        if self.pairs:
            opts.append(np.nonzero(ok[:, :, None] & ok[:, None, :] & np.triu(np.ones((D, D), bool), 1)))
        r, a, b = [np.concatenate(x) for x in zip(*opts)]
        c = cost(r, a, b)
        order = np.lexsort((c, r))                         # stable: ties keep option order
        best = order[np.r_[True, np.diff(r[order]) > 0]]
        out[r[best], 0] = np.where(a[best] < D, a[best], -1)
        out[r[best], 1] = np.where(b[best] < D, b[best], -1)
        return out

    def cost(self, size, late, g, kill, fading, tox, Ea, Eb, HKa, HKb):
        p = self.world.s.params
        main = np.exp(size)
        late = np.exp(late)
        ra, rb = np.zeros_like(main), np.zeros_like(main)      # escapees from drug a, drug b
        fm, fa, fb = np.exp(g - kill), np.exp(g - kill + HKa), np.exp(g - kill + HKb)
        h0, total = np.exp(p.hazard_a), self.horizon * p.hazard_tox * tox
        # permanent damage builds up over the horizon, then stays
        H = self.horizon
        total = total + p.hazard_tox * p.tox_lasting * tox * (H * (H - 1) / 2 + H * H)
        before = main.sum(-1)
        for _ in range(self.horizon):
            f = np.exp(-fading)
            ra = (ra + p.escape_fraction * Ea * main) * fa * f
            rb = (rb + p.escape_fraction * Eb * main) * fb * f
            main = main * fm * f
            if late is not None:
                main, ra, rb, late = main * late, ra * late, rb * late, None
            fading = fading * (1 - p.standard_tolerance)
            after = (main + ra + rb).sum(-1)
            total = total + h0 * (before * after) ** (p.hazard_b / 2)
            before = after
        # what is left at the end still matters: carry the last load forward
        return total + self.horizon * h0 * after ** p.hazard_b
