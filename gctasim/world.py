"""The truth. Only this module knows it; regimes see Observations.

All randomness is drawn up front and indexed by patient and months since
diagnosis, so every regime run on one seed meets the same patients, drugs and luck."""
from dataclasses import dataclass
import numpy as np


@dataclass
class Observation:
    """Everything a regime may see in one month. Rows are living patients."""
    month: int
    ids: np.ndarray
    age: np.ndarray          # months since diagnosis
    markers: np.ndarray      # 1, 0, or nan where no assay exists
    load: np.ndarray         # noisy log tumor load
    ps: np.ndarray           # noisy performance score, 0-100
    tox_event: np.ndarray    # toxicity event during the past month?
    died: np.ndarray         # ids of patients who died during the past month
    drugs: np.ndarray        # ids of drugs that exist now
    standard: np.ndarray     # ids of drugs approved from the start
    claimed: np.ndarray      # each existing drug's claimed target marker (-1 = none); may be wrong


class Scenario:
    """Patients, drugs and luck for one seed. Never modified by a run."""

    def __init__(self, params, seed, twists=None):
        from params import Twists
        self.params, self.seed, self.twists = params, seed, twists or Twists()
        p = params
        r_drug, r_pat, r_luck = [np.random.default_rng(s) for s in
                                 np.random.SeedSequence(seed).spawn(3)]
        M = p.n_markers
        self.months = p.arrival_months + p.followup_months

        # Assays
        late = r_drug.geometric(p.new_assays_per_month, M - p.n_assayable_at_start).cumsum()
        self.assay_month = np.r_[np.zeros(p.n_assayable_at_start, int), late]

        # Drugs: the standard ones come first
        arrivals = np.repeat(np.arange(p.arrival_months),
                             r_drug.poisson(p.new_drugs_per_month, p.arrival_months))
        S = p.n_standard_drugs
        self.drug_month = np.r_[np.zeros(S + p.n_new_drugs_at_start, int), arrivals]
        D = self.n_drugs = len(self.drug_month)
        self.drug_kind = r_drug.choice(
            ["good", "harmful", "mediocre"], D,
            p=[p.p_good, p.p_harmful, 1 - p.p_good - p.p_harmful]).astype(object)
        self.drug_kind[:S] = "standard"
        self.target = r_drug.integers(M, size=D)
        self.target[:S] = -1                                   # untargeted
        spread = np.exp(r_drug.normal(0, p.effect_sd, D))
        self.base_kill = np.where(self.drug_kind == "standard", p.standard_effect * spread, 0.0)
        self.target_kill = np.where(self.drug_kind == "good", p.good_effect,
                                    p.mediocre_effect) * spread
        self.target_kill[:S] = 0
        self.tox = np.where(self.drug_kind == "harmful", p.tox_harmful, p.tox_mean) \
            * np.exp(r_drug.normal(0, p.effect_sd, D))
        self.tox_marker = r_drug.integers(M, size=D)
        self.resist = np.exp(r_drug.uniform(np.log(p.resist_low), np.log(p.resist_high), D))

        # Claims come from their own random stream, so they leave everything else unchanged
        r_claim = np.random.default_rng([seed, 777])
        wrong = (self.target + r_claim.integers(1, M, D)) % M
        self.claimed = np.where(r_claim.random(D) < p.p_claim_right, self.target, wrong)
        self.claimed[:S] = -1
        if p.p_claim_right == 0:
            self.claimed[:] = -1

        # Twists also have their own random stream
        r_twist = np.random.default_rng([seed, 888])
        u, other = r_twist.random(D), (self.target + r_twist.integers(1, M, D)) % M
        mirage = (u < self.twists.p_mirage) & (self.drug_kind != "good") & (self.drug_kind != "standard")
        self.drug_kind[mirage] = "mirage"
        self.partner = other if self.twists.either_or else np.full(D, -1)
        self.partner[:S] = -1

        # Patients
        self.arrival = np.repeat(np.arange(p.arrival_months),
                                 r_pat.poisson(p.patients_per_month, p.arrival_months))
        N = self.n_patients = len(self.arrival)
        C = p.clone_slots
        self.prevalence = r_drug.uniform(p.marker_prev_low, p.marker_prev_high, M)
        founder = r_pat.random((N, M)) < self.prevalence
        flips = r_pat.random((N, C, M)) < p.clone_flip_p
        flips[:, 0] = False
        self.clone_markers = founder[:, None, :] ^ flips
        n_clones = r_pat.integers(1, p.max_founder_clones + 1, N)
        share = r_pat.exponential(size=(N, C)) * (np.arange(C) < n_clones[:, None])
        share /= share.sum(1, keepdims=True)
        with np.errstate(divide="ignore"):
            self.clone_size = np.log(share) + r_pat.normal(0, p.load_sd, (N, 1))
        self.growth = p.growth_mean * np.exp(r_pat.normal(0, p.growth_sd, (N, C)))
        self.frailty = r_pat.normal(0, p.frailty_sd, N)

        # Luck
        A = self.months + 1
        self.death_threshold = r_luck.exponential(size=N)      # dies when cumulative hazard passes this
        self.u_tox = r_luck.random((N, A))
        self.u_escape = r_luck.random((N, A, C), dtype=np.float32)
        self.z_load = r_luck.normal(size=(N, A))
        self.z_ps = r_luck.normal(size=(N, A))


    def hits(self, markers, d):
        """Does drug d act on tumor cells with these markers? markers: (..., M); d: matching shape (...)."""
        d = np.asarray(d)
        has = lambda m: np.take_along_axis(markers, np.maximum(m, 0)[..., None], -1)[..., 0] & (m >= 0)
        return has(self.target[d]) ^ has(self.partner[d])


def log_load(sizes):
    m = sizes.max(-1)
    safe = np.where(np.isfinite(m), m, 0)
    with np.errstate(divide="ignore"):
        return safe + np.log(np.exp(sizes - safe[..., None]).sum(-1))


class World:
    """One regime's run through a scenario."""

    def __init__(self, scenario):
        s = self.s = scenario
        N = s.n_patients
        self.month = 0
        self.size = s.clone_size.copy()
        self.markers = s.clone_markers.copy()
        self.growth = s.growth.copy()
        self.std_sens = np.ones((N, s.params.clone_slots, s.params.n_standard_drugs))  # fades with use
        self.cumhaz = np.zeros(N)
        self.death_month = np.full(N, -1)
        self.tox_event = np.zeros(N, bool)
        self.last_tox = np.zeros(N)
        self.mask = np.zeros(N)                 # how much smaller the tumor looks than it is
        self.damage = np.zeros(N)               # permanent toxicity so far
        self.last_test = np.zeros((N, s.params.n_markers), bool)
        self.just_died = np.zeros(0, int)
        self.assay_month = s.assay_month.copy()     # circle C can bring a test forward
        self.biopsies, self.proposed = [], []
        self.escapes = []                       # (patient, month, drug), for traces
        self.given = np.zeros((s.months, N, s.params.max_drugs_at_once), np.int16) - 1

    def alive(self):
        return np.flatnonzero((self.s.arrival <= self.month) & (self.death_month < 0))

    def continuing(self, i, d):
        """Was patient i[n] already on drug d[n] last month?"""
        if self.month == 0:
            return np.zeros(len(i), bool)
        return (self.given[self.month - 1, i] == np.asarray(d)[:, None]).any(1)

    def existing_drugs(self):
        return np.flatnonzero(self.s.drug_month <= self.month)

    def observe(self):
        s, p = self.s, self.s.params
        i = self.alive()
        age = self.month - s.arrival[i]
        L = log_load(self.size[i])
        retest = i[age % p.marker_retest_months == 0]
        if len(retest):
            LL = log_load(self.size[retest])
            share = np.exp(self.size[retest] - np.where(np.isfinite(LL), LL, 0)[:, None])
            seen = (self.markers[retest] & (share >= p.marker_detect_fraction)[..., None]).any(1)
            # with no tumor left there is nothing to test: keep the last result
            ok = np.isfinite(LL)
            self.last_test[retest[ok]] = seen[ok]
        markers = self.last_test[i].astype(float)
        markers[:, self.assay_month > self.month] = np.nan
        load = np.maximum(np.maximum(L, -99) - self.mask[i] + p.load_noise * s.z_load[i, age], p.load_floor)
        ps = 90 - 12 * np.clip(L, 0, 6) - 25 * (self.last_tox[i] + self.damage[i]) - 8 * s.frailty[i] \
            + p.ps_noise * s.z_ps[i, age]
        return Observation(self.month, i, age, markers, load, np.clip(ps, 0, 100),
                           self.tox_event[i].copy(), self.just_died.copy(),
                           self.existing_drugs(), np.arange(p.n_standard_drugs),
                           s.claimed[self.existing_drugs()])

    def step(self, ids, drugs):
        """Treat patients `ids` with `drugs` (rows of drug ids, -1 = none) for a month."""
        s, p = self.s, self.s.params
        i = self.alive()
        assert np.array_equal(ids, i), "every living patient needs a decision"
        drugs = np.asarray(drugs).reshape(len(i), p.max_drugs_at_once)
        assert np.isin(drugs[drugs >= 0], self.existing_drugs()).all(), "drug does not exist yet"
        assert not ((drugs[:, 0] >= 0) & (drugs[:, 0] == drugs[:, 1])).any(), "same drug twice"
        self.given[self.month, i] = drugs
        age = self.month - s.arrival[i]
        start_load = log_load(self.size[i])

        kill = np.zeros(self.size[i].shape)
        tox = np.zeros(len(i))
        bulk = self.markers[i, 0]                 # toxicity follows the patient, not the escapees
        for k in range(p.max_drugs_at_once):
            d = drugs[:, k]
            on = d >= 0
            strength = np.where(self.continuing(i, d), 1.0, p.first_month_effect)[:, None]
            hit = s.hits(self.markers[i], np.broadcast_to(d[:, None], (len(i), p.clone_slots)))
            std = np.flatnonzero(on & (d < p.n_standard_drugs))
            kill += on[:, None] * s.target_kill[d][:, None] * hit * strength
            kill[std] += strength[std] * s.base_kill[d[std]][:, None] * self.std_sens[i[std], :, d[std]]
            self.std_sens[i[std], :, d[std]] *= 1 - p.standard_tolerance
            tox += on * (s.tox[d] + p.tox_marker_extra * bulk[np.arange(len(i)), s.tox_marker[d]])
            # Escape: a hit clone throws off a copy lacking the target
            pe = on[:, None] * hit * s.resist[d][:, None] * np.isfinite(self.size[i])
            u = s.u_escape[i, age]
            u = u if k == 0 else (u * 7919) % 1
            for row, c in zip(*np.nonzero(u < pe)):
                free = np.flatnonzero(~np.isfinite(self.size[i[row]]))
                if len(free):
                    f, pid = free[0], i[row]
                    self.size[pid, f] = self.size[pid, c] + np.log(p.escape_fraction)
                    self.markers[pid, f] = self.markers[pid, c]
                    self.markers[pid, f, s.target[d[row]]] = False
                    if s.partner[d[row]] >= 0:
                        self.markers[pid, f, s.partner[d[row]]] = False
                    self.growth[pid, f] = self.growth[pid, c]
                    self.std_sens[pid, f] = self.std_sens[pid, c]
                    self.escapes.append((pid, self.month, d[row]))
                    # an escapee starts out growing free of this drug only
                    kill[row, f] = kill[row, c] - s.target_kill[d[row]] * strength[row, 0]
        self.size[i] += self.growth[i] - kill
        self.size[i] = np.where(self.size[i] < p.cure_log_size, -np.inf, self.size[i])

        mid = (np.maximum(start_load, -99) + np.maximum(log_load(self.size[i]), -99)) / 2
        self.cumhaz[i] += np.exp(s.frailty[i]) * (np.exp(p.hazard_a + p.hazard_b * mid)
                                                  + p.hazard_tox * (tox + self.damage[i]))
        self.damage[i] += p.tox_lasting * tox
        fooled = ((s.drug_kind[drugs] == "mirage") & (drugs >= 0)).any(1)
        if s.twists.mirage_targeted:
            main = self.markers[i, np.argmax(self.size[i], 1)]
            hit = np.stack([s.hits(main, drugs[:, k]) for k in range(p.max_drugs_at_once)], 1)
            fooled = ((s.drug_kind[drugs] == "mirage") & (drugs >= 0) & hit).any(1)
        rate = s.twists.mirage_rate
        self.mask[i] = np.where(fooled, self.mask[i] + rate, np.maximum(self.mask[i] - rate, 0))
        self.tox_event[i] = s.u_tox[i, age] < 1 - np.exp(-tox)
        self.last_tox[i] = tox
        dead = i[self.cumhaz[i] > s.death_threshold[i]]
        self.death_month[dead] = self.month
        self.just_died = dead
        self.month += 1

    def survival(self):
        """Months lived after diagnosis (censored at the end), and whether death was seen."""
        died = self.death_month >= 0
        end = np.where(died, self.death_month + 1, self.s.months)
        return end - self.s.arrival, died
