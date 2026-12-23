"""Decision rules. A regime sees Observations only. The one exception is
Oracle, which is handed the World because knowing the truth is its job."""
import numpy as np


def run(scenario, regime):
    from world import World
    w = World(scenario)
    if isinstance(regime, Oracle):
        regime.world = w
    regime.start(scenario.params.public(), np.random.default_rng([scenario.seed, 12345]))
    for _ in range(scenario.months):
        obs = w.observe()
        w.step(obs.ids, regime.decide(obs))
    return w


class Regime:
    name = "?"

    def start(self, params, rng):
        self.p, self.rng = params, rng

    def decide(self, obs):
        raise NotImplementedError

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
    """Every patient, every drug, re-ranked every month from everyone's data."""
    name = "GCTA"

    def __init__(self, ada=None):
        self.settings = ada

    def start(self, params, rng):
        super().start(params, rng)
        from ada import ADA
        self.ada, self.now = ADA(params, self.settings), {}

    def decide(self, obs):
        self.ada.learn(obs)
        new = (-2,) * self.p.max_drugs_at_once              # a first treatment is not a switch
        current = np.array([self.now.get(i, new) for i in obs.ids]).reshape(-1, len(new))
        out = self.ada.rank(obs, current=current).top()
        self.ada.decided(obs, out)
        self.now = {i: tuple(d) for i, d in zip(obs.ids, out)}
        return out


class Oracle(Regime):
    """Each month, tries every option on the true tumor for `horizon` months
    (expected escape included) and takes the one with the least total hazard.

    Options that cannot win are skipped: a toxic drug that kills none of a
    patient's clones, and any drug once no tumor is left."""

    def __init__(self, pairs=True, horizon=12, prune=True):
        self.pairs, self.horizon, self.prune = pairs, horizon, prune
        self.name = "Oracle" if pairs else "Oracle, one drug at a time"

    def decide(self, obs):
        w, s = self.world, self.world.s
        p = s.params
        out = self.blank(obs)
        i, D = obs.ids, s.n_drugs
        if not len(i):
            return out
        size, mk, g = w.size[i], w.markers[i], w.growth[i]
        there = np.isfinite(size)
        # Per patient, drug and clone. The extra last drug means "no drug".
        hit = mk[:, :, s.target].transpose(0, 2, 1) & (s.target >= 0)[None, :, None]
        pad = lambda x: np.concatenate([x, np.zeros_like(x[:, :1])], 1)
        HK = pad(s.target_kill[None, :, None] * hit)
        B = np.zeros(hit.shape)                            # standard drugs, which fade with use
        B[:, :p.n_standard_drugs] = (s.base_kill[:p.n_standard_drugs] * w.std_sens[i]).transpose(0, 2, 1)
        B = pad(B)
        K = HK + B
        E = pad(s.resist[None, :, None] * hit)
        T = pad(s.tox + p.tox_marker_extra * mk[:, 0][:, s.tox_marker])

        ok = np.zeros((len(i), D), bool)
        ok[:, obs.drugs] = True
        if self.prune:
            ok &= ((K[:, :D] > 0) & there[:, None]).any(-1) | (T[:, :D] <= 0)
            ok &= there.any(1)[:, None]
        # Every (patient, option) as one row; "no drug" first so that it wins ties
        opts = [(np.arange(len(i)), np.full(len(i), D), np.full(len(i), D))]
        r, a = np.nonzero(ok)
        opts.append((r, a, np.full(len(r), D)))
        if self.pairs:
            opts.append(np.nonzero(ok[:, :, None] & ok[:, None, :] & np.triu(np.ones((D, D), bool), 1)))
        r, a, b = [np.concatenate(x) for x in zip(*opts)]
        start = np.ones((len(i), D + 1))                   # first month at reduced strength
        for d in obs.drugs:
            start[~w.continuing(i, np.full(len(i), d)), d] = p.first_month_effect
        late = (1 - start)[:, :, None] * K                 # kill missed while a drug takes hold
        cost = self.cost(size[r] + 0.0, late[r, a] + late[r, b], g[r], HK[r, a] + HK[r, b], B[r, a] + B[r, b], T[r, a] + T[r, b],
                         E[r, a], E[r, b], HK[r, a], HK[r, b])
        order = np.lexsort((cost, r))                      # stable: ties keep option order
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
