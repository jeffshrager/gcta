"""The Adaptive Decision Algorithm: learns from every patient-month, ranks options.

It sees Observations only. Its settings below are its own assumptions, not the
world's true values.

LOAD MODEL. For each patient, month to month:
    true load' = true load + own growth + (effects of drugs given) + small shocks
    seen load  = true load + scan noise
Drug effects are shared by all patients: the typical drug's effect, and for each drug
its departure from typical, one adjustment per marker, and a drift with months of
exposure. There is also a one-time cost of starting any drug. The typical effect is learned, and is where a new drug starts. Differencing noisy
scans would make a drug look good merely because it was started after an unlucky
scan. Instead each patient gets a Kalman filter, run on the scans AND on the drug
covariates (de Jong's augmented filter). What comes out is an ordinary Bayesian
linear regression with independent errors, updated exactly by adding up X'X and X'y.

TOXICITY MODEL. A linear regression of monthly toxicity events on the same covariates.

HIDDEN GROWTH (joint=True). A drug may improve scans more than it helps. Each drug gets a rate at
which the real tumor outgrows the scanned one while it is taken, estimated from deaths. How much
drugs differ in this is learned too, so if scans prove honest the correction fades away.

RISK MODEL. Monthly death hazard = exp(a + b*load) + c*toxicity, refitted to the deaths seen."""
from dataclasses import dataclass
import numpy as np
from scipy.optimize import minimize
from scipy.stats import norm
from scipy.linalg.lapack import dpotrf, dpotri


@dataclass
class AdaSettings:
    horizon: int = 12               # months ahead over which benefit is counted
    lam: float = 0.1                # months of life per (nat learned x similar future patient)
    planning_months: int = 60       # how far ahead future patients are counted
    similarity_scale: float = 2.0   # marker mismatches over which similarity fades
    switch_cost: float = 0.25       # months of expected benefit a switch must gain, at any time
    settle_cost: float = 1.0        # extra gain needed right after starting a course ...
    settle_months: int = 3          # ... fading to nothing over this many months
    new_drug_prior: str = "pooled"  # or "best": as good as the current best contender
    typical_prevalence: float = 0.3 # markers are centered here; unknown markers count as average
    growth: tuple = (0.10, 0.10)    # prior mean, sd of average growth
    own_growth_sd: float = 0.05     # patients differ
    shock_sd: float = 0.03
    starting: tuple = (0.0, 0.10)   # prior mean, sd of the load cost of a drug's first month
    typical: tuple = (0.0, 0.10)    # prior mean, sd of the typical drug's effect
    effect_sd: float = 0.10         # starting guesses; then pooled across drugs
    marker_sd: float = 0.10
    claimed: tuple = (-0.05, 0.15)  # prior mean, sd for a drug's claimed target marker
    exposure_sd: float = 0.03
    tox: tuple = (0.15, 0.15)       # prior mean, sd of a drug's monthly toxicity rate
    tox_marker_sd: float = 0.08
    surprise_memory: float = 0.7    # share of past surprise carried into the next month
    surprise_level: float = 3.0     # running total (in sd) that counts as a surprise
    watch_deaths: bool = False      # learn whether patients on a drug die more than their scans predict
    death_prior: float = 4.0        # ... starting from "as predicted", worth this many expected deaths
    joint: bool = False             # learn each drug's hidden growth from deaths
    hidden_sd: float = 0.10         # starting guess at its spread among drugs, per month
    hidden_carry: float = 0.8       # share of hidden growth still hidden a month after stopping the drug
    joint_rounds: int = 6
    report_missing: float = 0.0     # share of monthly reports that never arrive (more if doing badly)
    report_lag: int = 0             # months before what others' reports teach can be used
    toxic_ratio: float = 2.0        # a drug this many times as toxic as standard drugs ...
    toxic_sure: float = 0.95        # ... with this certainty is too toxic
    pool_strength: float = 4.0      # starting guess is worth this many drugs
    value_info: float = 0.0         # weight on the value of information (1 = future patients count fully)
    course_months: int = 6          # what one patient's course teaches is reckoned over this many months


@dataclass
class Ranking:
    """Options for each patient, best first. Rows follow obs.ids."""
    options: np.ndarray     # option number -> drug ids (-1 = none)
    order: np.ndarray       # patients x options
    score: np.ndarray       # the rest are patients x options, by option number
    benefit: np.ndarray     # expected months lived within the horizon
    info: np.ndarray        # information part of the score, in months
    drift: np.ndarray       # predicted monthly change in log load
    drift_sd: np.ndarray
    tox: np.ndarray         # predicted monthly toxicity intensity

    def top(self):
        return self.options[self.order[:, 0]]


class Regression:
    """Bayesian linear regression whose columns come in per-drug blocks. Columns
    belong to named groups; those in one group share a spread, learned from all drugs."""
    fast = False

    def __init__(self, shared, priors):
        self.priors = {g: tuple(p) for g, p in priors.items()}      # group -> (mean, sd)
        self.sd = {g: p[1] for g, p in priors.items()}
        self.group = np.array([], object)
        self.XX, self.Xy, self.m0 = np.zeros((0, 0)), np.zeros(0), np.zeros(0)
        self.grow(shared)

    def grow(self, groups, means=None):
        self.group = np.r_[self.group, np.array(groups, object)]
        add = len(self.group) - len(self.Xy)
        self.XX, self.Xy = np.pad(self.XX, (0, add)), np.pad(self.Xy, (0, add))
        self.m0 = np.r_[self.m0, [self.priors[g][0] for g in groups] if means is None else means]
        self.n = len(self.group)
        self.solve()

    def add(self, X, y):
        self.XX += X.T @ X
        self.Xy += X.T @ y

    def solve(self):
        prec = np.array([self.sd[g] for g in self.group], float) ** -2
        if self.fast:
            self.cov = self.quick_inverse(prec)
        else:
            self.cov = np.linalg.inv(self.XX + np.diag(prec))
            self.cov = (self.cov + self.cov.T) / 2
        self.mean = self.cov @ (self.Xy + prec * self.m0)

    def quick_inverse(self, prec):
        """The same matrix, sooner: columns with no data yet are independent of the rest, so only
        the others need inverting. Off by default because it changes rounding, and rounding settles
        exact ties between untried drugs, so earlier runs would not reproduce to the letter."""
        used, cov = np.flatnonzero(np.diag(self.XX) > 0), np.diag(1 / prec)
        if len(used):
            A = self.XX[np.ix_(used, used)]
            A[np.diag_indices(len(used))] += prec[used]
            half, bad = dpotrf(A, lower=1, clean=1)
            assert not bad, "precision matrix is not positive definite"
            C = dpotri(half, lower=1)[0]
            cov[np.ix_(used, used)] = np.tril(C) + np.tril(C, -1).T
        return cov

    def pool(self, strength):
        """One EM step on each spread; strength[g] is how many columns the starting guess is worth."""
        sq = (self.mean - self.m0) ** 2 + np.diag(self.cov)
        tried = np.diag(self.XX) > 0
        for g, k in strength.items():
            c = tried & (self.group == g)
            self.sd[g] = np.sqrt((k * self.priors[g][1] ** 2 + sq[c].sum()) / (k + c.sum()))


class ADA:
    S = 3                               # shared load columns: growth, drugs being taken, drugs just started

    def __init__(self, public, settings=None):
        self.pub, self.a = public, settings or AdaSettings()
        a, M = self.a, public.n_markers
        self.M, self.B, self.D = M, M + 2, 0          # block: average, markers, exposure
        self.load = Regression(["growth", "typical", "starting"], dict(
            growth=a.growth, starting=a.starting, typical=a.typical, average=(0.0, a.effect_sd), marker=(0.0, a.marker_sd),
            claimed=a.claimed, exposure=(0.0, a.exposure_sd)))
        self.toxm = Regression([], dict(average=a.tox, marker=(0.0, a.tox_marker_sd)))
        self.tox_noise = 0.35                         # sd of a yes/no event near these rates
        self.seen_at = {}                             # patient id -> markers when first seen
        self.course = {}                              # patient id -> (drugs, months on them)
        self.pt = {}                                  # patient id -> row in the arrays below
        self.m0 = np.zeros((0, 2))                    # filter: (load, own growth), covariates zero
        self.Mb = np.zeros((0, 2, self.S))                 # ... and its dependence on the coefficients
        self.P = np.zeros((0, 2, 2))
        self.exposure = np.zeros((0, 0))
        self.behind = np.zeros((0, 0))                # months of hidden growth each patient carries, by drug
        self.behind_rows = []
        self.last = None                              # (rows, markers, drugs) of last month's decision
        self.risk = np.array([-4.0, 1.0, np.log(0.03)])
        self.risk_rows, self.seen_markers, self.months = [], [], 0
        self.running, self.alarm = np.zeros(0), {}    # surprise so far; this month's surprises, + = worse
        self.react, self.hinted, self.n_alarms = False, set(), 0
        self.deaths, self.expected = np.zeros(0), np.zeros(0)       # per drug
        self.hidden, self.hidden_var = np.zeros(0), np.zeros(0)     # per drug
        self.hidden_sd = self.a.hidden_sd
        self.past, self.luck = [], np.random.default_rng(4242)
        self.zz = [0.0, 0]                            # calibration check: squared surprises

    # ------------------------------------------------------------------ learning
    def _grow(self, claimed):
        """Make room for drugs that have just appeared."""
        n_drugs = len(claimed)
        if n_drugs <= self.D:
            return
        groups = []
        for d in range(self.D, n_drugs):
            g = ["average"] + ["marker"] * self.M + ["exposure"]
            if claimed[d] >= 0:
                g[1 + claimed[d]] = "claimed"
            groups += g
        means = np.array([self.load.priors[g][0] for g in groups])
        if self.a.new_drug_prior == "best" and self.D:
            means[::self.B] = min(self.load.mean[self.S::self.B].min(), 0)
        self.load.grow(groups, means)
        self.toxm.grow((["average"] + ["marker"] * self.M) * (n_drugs - self.D))
        self.Mb = np.pad(self.Mb, ((0, 0), (0, 0), (0, self.load.n - self.Mb.shape[2])))
        self.exposure = np.pad(self.exposure, ((0, 0), (0, n_drugs - self.D)))
        self.behind = np.pad(self.behind, ((0, 0), (0, n_drugs - self.D)))
        self.deaths = np.pad(self.deaths, (0, n_drugs - self.D))
        self.expected = np.pad(self.expected, (0, n_drugs - self.D))
        self.hidden = np.pad(self.hidden, (0, n_drugs - self.D))
        self.hidden_var = np.pad(self.hidden_var, (0, n_drugs - self.D), constant_values=self.hidden_sd ** 2)
        self.D = n_drugs

    def _centered(self, markers):
        return np.where(np.isnan(markers), 0, markers - self.a.typical_prevalence)

    def _blocks(self, rows, xm, d):
        """Load-model covariates of drug d[i] for the patient in rows[i]."""
        out = np.empty((len(d), self.B))
        out[:, 0], out[:, 1:-1] = 1, xm
        out[:, -1] = np.log1p(self.exposure[rows, d])
        return out

    def learn(self, obs):
        """Take in this month's observations, given what was decided last month."""
        a, r = self.a, self.pub.load_noise ** 2
        self._grow(obs.claimed)                    # drugs are numbered in order of appearance
        self.months += 1
        if self.last is not None:
            rows, xm, drugs, tau, started = self.last
            n = len(rows)
            X, XT = np.zeros((n, self.load.n)), np.zeros((n, self.toxm.n))
            X[:, 0], X[:, 1], X[:, 2] = 1, (drugs >= 0).sum(1), started
            for k in range(drugs.shape[1]):
                on = np.flatnonzero(drugs[:, k] >= 0)
                d = drugs[on, k]
                X[on[:, None], self.S + d[:, None] * self.B + np.arange(self.B)] = self._blocks(rows[on], xm[on], d)
                XT[on[:, None], d[:, None] * (self.M + 1) + np.arange(self.M + 1)] = \
                    np.c_[np.ones(len(on)), xm[on]]
            died = np.isin(self.ids_last, obs.died)
            L_now = self._load_now(rows)[0]
            self.risk_rows.append(np.c_[L_now, tau, died])
            if a.joint:
                on = (drugs[:, :, None] == np.arange(self.D)).any(1)
                was = self.behind[rows]
                now = np.where(on, was + 1, was * a.hidden_carry)
                self.behind[rows] = now
                self.behind_rows.append((was + now) / 2)        # at mid-month
            h = np.exp(np.minimum(self.risk[0] + self.risk[1] * L_now, 5)) + np.exp(self.risk[2]) * tau
            for k in range(drugs.shape[1]):
                on = drugs[:, k] >= 0
                np.add.at(self.deaths, drugs[on, k], died[on])
                np.add.at(self.expected, drugs[on, k], 1 - np.exp(-h[on]))
            # predict
            self.m0[rows, 0] += self.m0[rows, 1]
            self.Mb[rows, 0] += self.Mb[rows, 1] + X
            F = np.array([[1, 1], [0, 1.0]])
            self.P[rows] = F @ self.P[rows] @ F.T + np.diag([a.shock_sd ** 2, 0])
            for k in range(drugs.shape[1]):
                on = drugs[:, k] >= 0
                self.exposure[rows[on], drugs[on, k]] += 1
            # correct, for survivors whose tumor is visible
            at = {pid: n for n, pid in enumerate(obs.ids)}
            now = np.array([at.get(pid, -1) for pid in self.ids_last], int)
            alive = now >= 0
            told = np.ones(n, bool)
            if a.report_missing:                   # patients doing badly are lost track of more often
                bad = np.zeros(n, bool)
                bad[alive] = obs.load[now[alive]] > self.m0[rows[alive], 0] + self.Mb[rows[alive], 0] @ self.load.mean
                told = self.luck.random(n) >= a.report_missing * np.where(bad, 1.5, 0.5)
            took = alive & told & (drugs >= 0).any(1)
            self.toxm.add(XT[took] / self.tox_noise, obs.tox_event[now[took]] / self.tox_noise)
            vis = alive.copy()
            vis[alive] = obs.load[now[alive]] > self.pub.load_floor
            vis &= told
            v = rows[vis]
            S = self.P[v, 0, 0] + r
            K = self.P[v][:, :, 0] / S[:, None]
            e = obs.load[now[vis]] - self.m0[v, 0]
            E = self.Mb[v, 0].copy()
            if len(v):
                pv = S + ((E @ self.load.cov) * E).sum(1)
                self.zz[0] += ((e - E @ self.load.mean) ** 2 / pv).sum()
                self.zz[1] += len(v)
                z = (e - E @ self.load.mean) / np.sqrt(pv)
                self.running[v] = a.surprise_memory * self.running[v] + z
            self.load.add(E / np.sqrt(S)[:, None], e / np.sqrt(S))
            self.m0[v] += K * e[:, None]
            self.Mb[v] -= K[:, :, None] * E[:, None, :]
            self.P[v] -= K[:, :, None] * self.P[v][:, None, 0, :]
            self.alarm = {}
            if self.react:
                hit = v[np.abs(self.running[v]) > a.surprise_level]
                who = dict(zip(rows, self.ids_last))
                for row in hit:
                    self.alarm[who[row]] = np.sign(self.running[row])
                # this patient is not behaving as thought: trust their own scans more from here on
                self.P[hit, 1, 1] += a.own_growth_sd ** 2
                self.running[hit] = 0
                self.n_alarms += len(hit)
            if self.months % 3 == 0:
                k = a.pool_strength
                self.load.pool(dict(average=k, marker=k * self.M, claimed=k, exposure=k))
                self.toxm.pool(dict(average=k, marker=k * self.M))
                self._fit_risk()
            self.load.solve()
            self.toxm.solve()
        self._admit(obs)
        if a.report_lag:
            self.past.append((self.load.mean, self.load.cov, self.toxm.mean, self.risk, self.deaths.copy(),
                              self.expected.copy(), self.hidden.copy(), self.hidden_var.copy()))
            self.past = self.past[-a.report_lag - 1:]

    def _as_reported(self):
        """Context: use shared knowledge as it stood `report_lag` months ago."""
        import contextlib

        @contextlib.contextmanager
        def lagged():
            if not self.a.report_lag or not self.past:
                yield
                return
            keep = (self.load.mean, self.load.cov, self.toxm.mean, self.risk, self.deaths, self.expected,
                    self.hidden, self.hidden_var)
            m, C, t, risk, dd, ee, hh, vv = self.past[0]
            k, kt = len(m), len(t)
            sd = np.array([self.load.sd[g] for g in self.load.group[k:]], float)
            cov = np.zeros((self.load.n, self.load.n)); cov[:k, :k] = C
            cov[np.arange(k, self.load.n), np.arange(k, self.load.n)] = sd ** 2
            self.load.mean, self.load.cov = np.r_[m, self.load.m0[k:]], cov
            self.toxm.mean = np.r_[t, self.toxm.m0[kt:]]
            self.risk = risk
            self.deaths, self.expected = [np.pad(x, (0, self.D - len(x))) for x in (dd, ee)]
            self.hidden = np.pad(hh, (0, self.D - len(hh)))
            self.hidden_var = np.pad(vv, (0, self.D - len(vv)), constant_values=self.hidden_sd ** 2)
            try:
                yield
            finally:
                (self.load.mean, self.load.cov, self.toxm.mean, self.risk, self.deaths, self.expected,
                 self.hidden, self.hidden_var) = keep
        return lagged()

    def death_ratio(self):
        """Each drug's deaths over those its patients' scans predicted, shrunk toward 1."""
        if not self.a.watch_deaths:
            return np.ones(self.D)
        k = self.a.death_prior
        return (k + self.deaths) / (k + self.expected)

    def too_toxic(self, standard):
        """Drugs confidently more toxic than standard ones."""
        from scipy.stats import norm
        c = np.arange(self.D) * (self.M + 1)
        m, sd = self.toxm.mean[c], np.sqrt(np.diag(self.toxm.cov)[c])
        limit = self.a.toxic_ratio * max(m[standard].mean(), 0.05)
        return {int(d) for d in np.flatnonzero(norm.cdf((m - limit) / sd) > self.a.toxic_sure) if d not in standard}

    def hint_fast_growth(self, pid):
        """A doctor recorded that this tumor seems aggressive: expect faster growth."""
        if pid in self.pt and pid not in self.hinted:
            self.hinted.add(pid)
            self.m0[self.pt[pid], 1] += self.a.own_growth_sd

    def forget(self, pid):
        """Stop following a patient. What was learned from them stays."""
        self.pt.pop(pid, None)
        self.course.pop(pid, None)

    def _admit(self, obs):
        new = [n for n, pid in enumerate(obs.ids) if pid not in self.pt]
        for n in new:
            self.pt[obs.ids[n]] = len(self.seen_markers)
            self.seen_markers.append(obs.markers[n])
            self.seen_at[obs.ids[n]] = obs.markers[n]
        k = len(new)
        if k:
            m = np.zeros((k, 2)); m[:, 0] = obs.load[new]
            self.m0 = np.r_[self.m0, m]
            self.Mb = np.r_[self.Mb, np.zeros((k, 2, self.load.n))]
            P = np.zeros((k, 2, 2))
            P[:, 0, 0], P[:, 1, 1] = self.pub.load_noise ** 2, self.a.own_growth_sd ** 2
            self.P = np.r_[self.P, P]
            self.running = np.r_[self.running, np.zeros(k)]
            self.exposure = np.r_[self.exposure, np.zeros((k, self.D))]
            self.behind = np.r_[self.behind, np.zeros((k, self.D))]

    def _fit_risk(self):
        L, tau, died = np.concatenate(self.risk_rows).T
        if not self.a.joint:
            self.risk = self._risk_given(L, tau, died, self.risk)
            return
        # Mirages can be explained two ways: these drugs hide growth, or tumor size hardly matters to
        # survival. The second makes the first irrelevant and is a trap, so each fit starts from the
        # prior belief that size matters, and the two parts are then fitted in turn until they agree.
        E = np.concatenate([np.pad(x, ((0, 0), (0, self.D - x.shape[1]))) for x in self.behind_rows])
        self.behind_rows = [E]
        self.risk_rows = [np.c_[L, tau, died]]
        self.risk = np.array(self.RISK_PRIOR)
        for _ in range(self.a.joint_rounds):
            self._fit_hidden(L, tau, died, E)
            self.risk = self._risk_given(L + E @ self.hidden, tau, died, self.risk)

    RISK_PRIOR = (-4.0, 1.0, np.log(0.03))

    def _risk_given(self, L, tau, died, start):
        m, sd = np.array(self.RISK_PRIOR), np.array([1.0, 0.5, 1.0])

        def loss(q):
            h1 = np.exp(np.clip(q[0] + q[1] * L, -30, 5))
            h2 = np.exp(q[2]) * tau
            h = h1 + h2 + 1e-9
            g = np.where(died > 0, 1 / np.expm1(np.minimum(h, 50)), -1.0)    # d loglik / d h
            ll = np.where(died > 0, np.log(-np.expm1(-h)), -h).sum()
            z = (q - m) / sd
            return -ll + (z ** 2).sum() / 2, -np.array([(g * h1).sum(), (g * h1 * L).sum(), (g * h2).sum()]) + z / sd
        return minimize(loss, start, jac=True, method="L-BFGS-B").x

    def _fit_hidden(self, L, tau, died, E):
        """Each drug's hidden growth: its posterior on a grid, given the current risk model."""
        grid = np.linspace(-0.3, 0.6, 46)
        a, b, c = self.risk[0], self.risk[1], np.exp(self.risk[2])
        found = []
        for d in range(self.D):
            r = np.flatnonzero(E[:, d] > 0.05)
            rest = L[r] + E[r] @ self.hidden - E[r, d] * self.hidden[d]
            h = np.exp(np.clip(a + b * (rest[:, None] + grid * E[r, d][:, None]), -30, 4)) + c * tau[r, None] + 1e-9
            ll = np.where(died[r, None] > 0, np.log(-np.expm1(-h)), -h).sum(0) - (grid / self.hidden_sd) ** 2 / 2
            w = np.exp(ll - ll.max()); w /= w.sum()
            self.hidden[d] = w @ grid
            self.hidden_var[d] = w @ (grid - self.hidden[d]) ** 2
            if len(r):
                found.append(self.hidden[d] ** 2 + self.hidden_var[d])
        k = self.a.pool_strength
        self.hidden_sd = np.sqrt((k * self.a.hidden_sd ** 2 + sum(found)) / (k + len(found)))

    def hidden_now(self, ids):
        """How much larger each patient's tumor is thought to be than it looks."""
        return self.behind[[self.pt[pid] for pid in ids]] @ self.hidden if len(ids) else np.zeros(0)

    # ------------------------------------------------------------------ predicting
    def _load_now(self, rows):
        """Current load: mean and variance."""
        Mb = self.Mb[rows, 0]
        return (self.m0[rows, 0] + Mb @ self.load.mean,
                self.P[rows, 0, 0] + ((Mb @ self.load.cov) * Mb).sum(1))

    def predict(self, obs, options):
        """Monthly drift in load (mean, sd), toxicity, and information, patients x options."""
        rows = np.array([self.pt[i] for i in obs.ids], int)
        n, xm, B = len(rows), self._centered(obs.markers), self.B
        beta, cov = self.load.mean, self.load.cov
        G = self.Mb[rows, 1].copy(); G[:, 0] += 1             # own growth's tie to the coefficients
        GC = G @ cov
        mean0 = self.m0[rows, 1] + G @ beta
        var0 = self.P[rows, 1, 1] + (GC * G).sum(1)
        S = self.P[rows, 0, 0] + self.a.shock_sd ** 2 + self.pub.load_noise ** 2
        drift, var = np.tile(mean0[:, None], len(options)), np.tile(var0[:, None], len(options))
        own, tox = np.zeros((n, len(options))), np.zeros((n, len(options)))
        XT = np.c_[np.ones(n), xm]
        X, eff, vself, tie, tx, cols = {}, {}, {}, {}, {}, {}
        for d in np.unique(options[options >= 0]):
            c = cols[d] = np.r_[1, self.S + d * B:self.S + (d + 1) * B]
            X[d] = np.c_[np.ones(n), self._blocks(rows, xm, np.full(n, d))]
            eff[d] = X[d] @ beta[c]
            vself[d] = ((X[d] @ cov[np.ix_(c, c)]) * X[d]).sum(1)
            tie[d] = (GC[:, c] * X[d]).sum(1)
            t = slice(d * (self.M + 1), (d + 1) * (self.M + 1))
            tx[d] = -np.log1p(-np.clip(XT @ self.toxm.mean[t], 0.0, 0.95))
        for o, ds in enumerate(options):
            ds = ds[ds >= 0]
            for k, d in enumerate(ds):
                drift[:, o] += eff[d]; own[:, o] += vself[d]; var[:, o] += 2 * tie[d]; tox[:, o] += tx[d]
                for d2 in ds[:k]:
                    own[:, o] += 2 * ((X[d] @ cov[np.ix_(cols[d], cols[d2])]) * X[d2]).sum(1)
        info = 0.5 * np.log1p(own / S[:, None])               # nats, from one patient-month
        return drift, np.sqrt(np.maximum(var + own, 1e-12)), tox, info

    def _survival(self, obs, drift, sd, tox, starting, ratio, unseen=0.0):
        """Expected months lived within the horizon, averaging over uncertainty in the drift."""
        rows = np.array([self.pt[i] for i in obs.ids], int)
        L = self._load_now(rows)[0][:, None] + unseen + starting * max(self.load.mean[2], 0)
        a, b, c = self.risk[0], self.risk[1], np.exp(self.risk[2])
        z, wt = np.polynomial.hermite_e.hermegauss(5)
        total = np.zeros_like(drift)
        for zk, wk in zip(z, wt / wt.sum()):
            step = b * (drift + zk * sd)
            h, up, H = np.exp(np.minimum(a + b * L + step / 2, 5)), np.exp(np.minimum(step, 5)), 0
            for t in range(1, self.a.horizon + 1):
                H = H + ratio * h + c * tox
                total += wk * np.exp(-H)
                h = np.minimum(h * up, 150)
        return total

    def _starts(self, ids, options):
        """How many drugs each patient would be newly starting under each option."""
        nothing = (-1,) * options.shape[1]
        on = np.array([self.course.get(i, (nothing, 0))[0] for i in ids]).reshape(-1, options.shape[1])
        new = ~(options[None, :, :, None] == on[:, None, None, :]).any(3)
        return ((options >= 0)[None] & new).sum(2)

    def similar_future_patients(self, obs):
        if not len(obs.ids):
            return np.zeros(0)
        past = np.array(self.seen_markers[-200:])
        diff = np.abs(obs.markers[:, None, :] - past[None])
        near = np.exp(-np.nansum(diff, 2) / self.a.similarity_scale).mean(1)
        return near * len(self.pt) / max(self.months, 1) * self.a.planning_months

    def rank(self, obs, options=None, current=None, lam=None, new_drugs_for=None):
        """Rank options (default: nothing, or any one drug) for every living patient.
        current: what each is on now; a row of -2 means just diagnosed, so nothing to switch from.
        new_drugs_for: which patients may have non-standard drugs (default: all)."""
        lam = self.a.lam if lam is None else lam
        K = self.pub.max_drugs_at_once
        if options is None:
            options = np.full((len(obs.drugs) + 1, K), -1)
            options[1:, 0] = obs.drugs
        with self._as_reported():
            drift, sd, tox, info = self.predict(obs, options)
            each = np.r_[self.death_ratio(), 1.0]               # last = no drug
            unseen = 0.0
            if self.a.joint:
                drift = drift + np.r_[self.hidden, 0][options].sum(1)
                sd = np.sqrt(sd ** 2 + np.r_[self.hidden_var, 0][options].sum(1))
                unseen = self.hidden_now(obs.ids)[:, None]
            benefit = self._survival(obs, drift, sd, tox, self._starts(obs.ids, options), each[options].prod(1), unseen)
        bonus = lam * info * self.similar_future_patients(obs)[:, None] if lam else 0 * info
        if self.a.value_info:
            with self._as_reported():
                bonus = bonus + self.a.value_info * self.value_of_information(obs, options, benefit)
        score = benefit + bonus
        if current is not None:
            same = (np.sort(options, 1)[None] == np.sort(current, 1)[:, None]).all(2)
            score = score - self.switching_cost(obs)[:, None] * (~same & (current[:, :1] > -2))
        if new_drugs_for is not None:
            novel = ~np.isin(options, [-1, *obs.standard]).all(1)
            score = np.where(novel[None] & ~new_drugs_for[:, None], -np.inf, score)
        return Ranking(options, np.argsort(-score, 1, kind="stable"), score, benefit, bonus, drift, sd, tox)

    def own_variance(self, obs, options):
        """Uncertainty in each option's effect on monthly drift, patients x options."""
        rows = np.array([self.pt[i] for i in obs.ids], int)
        S = self.P[rows, 0, 0] + self.a.shock_sd ** 2 + self.pub.load_noise ** 2
        return S[:, None] * np.expm1(2 * self.predict(obs, options)[3])

    def months_per_drift(self, obs, options, benefit):
        """Months of life lost (within the horizon) per unit of extra monthly drift, for each patient."""
        drift, sd, tox, _ = self.predict(obs, options)
        n = self._starts(obs.ids, options)
        up, down = [self._survival(obs, drift + e, sd, tox, n, 1.0) for e in (0.02, -0.02)]
        return np.maximum((down - up).max(1) / 0.04, 1e-6)

    def value_of_information(self, obs, options, benefit):
        """Months that later, similar patients are expected to gain because this patient's course on an
        option may change which option looks best (the knowledge gradient). It is zero for a drug
        already known, and for one that no plausible result would make the choice."""
        a, r = self.a, self.pub.load_noise ** 2
        if len(options) < 2 or not len(benefit):
            return np.zeros_like(benefit)
        slope = self.months_per_drift(obs, options, benefit)[:, None]
        own, m = self.own_variance(obs, options), a.course_months
        noise = a.own_growth_sd ** 2 + a.shock_sd ** 2 / m + 12 * r / m ** 3   # error in one course's slope
        move = own / np.sqrt(own + noise) * slope                  # sd of the change in estimated benefit
        top = np.sort(benefit, 1)
        rival = np.where(benefit == top[:, -1:], top[:, -2:-1], top[:, -1:])
        z = -np.abs(benefit - rival) / np.maximum(move, 1e-9)
        gain = move * (z * norm.cdf(z) + norm.pdf(z))
        return gain * self.similar_future_patients(obs)[:, None]

    def switching_cost(self, obs):
        """Guards against thrashing: a new course gets time to show what it does, unless
        the case for leaving is strong. A failing or toxic drug loses expected benefit,
        so it can still be left early."""
        on = np.array([self.course.get(i, (None, 0))[1] for i in obs.ids], float)
        new = np.maximum(0, 1 - on / self.a.settle_months) * (on > 0)
        new = new * np.array([self.alarm.get(i, 0) <= 0 for i in obs.ids], float)   # doing badly: free to go
        return self.a.switch_cost + self.a.settle_cost * new

    def decided(self, obs, drugs):
        """Record what patients actually got (not necessarily what was recommended)."""
        rows = np.array([self.pt[i] for i in obs.ids], int)
        xm = self._centered(obs.markers)
        tau = np.zeros(len(rows))
        XT = np.c_[np.ones(len(rows)), xm]
        for k in range(drugs.shape[1]):
            on = np.flatnonzero(drugs[:, k] >= 0)
            cols = drugs[on, k][:, None] * (self.M + 1) + np.arange(self.M + 1)
            tau[on] += -np.log1p(-np.clip((XT[on] * self.toxm.mean[cols]).sum(1), 0, 0.95))
        nothing = (-1,) * drugs.shape[1]
        on = np.array([self.course.get(i, (nothing, 0))[0] for i in obs.ids]).reshape(-1, drugs.shape[1])
        started = ((drugs >= 0) & ~(drugs[:, :, None] == on[:, None, :]).any(2)).sum(1)
        self.last, self.ids_last = (rows, xm, np.array(drugs), tau, started), obs.ids.copy()
        for pid, ds in zip(obs.ids, np.sort(drugs, 1)):
            was, n = self.course.get(pid, (None, 0))
            self.course[pid] = (tuple(ds), n + 1 if was == tuple(ds) else 1)

    # ------------------------------------------------------------------ what it believes
    def versus(self, drugs, markers, standard):
        """Contrast vectors, drugs x patients x coefficients: each drug's monthly effect on load
        minus the average standard drug's, a few months into treatment. Negative = better."""
        xm = self._centered(np.atleast_2d(markers))
        V = np.zeros((len(drugs), len(xm), self.load.n))
        for k, d in enumerate(drugs):
            for e, wt in [(d, 1.0)] + [(s, -1.0 / len(standard)) for s in standard]:
                c = self.S + e * self.B
                V[k, :, c] += wt
                V[k, :, c + 1:c + 1 + self.M] += wt * xm
                V[k, :, c + self.M + 1] += wt * np.log1p(3)
        return V

    def marker_effects(self):
        """Posterior mean and sd of each marker's effect on load, drugs x markers."""
        c = self.S + np.arange(self.D)[:, None] * self.B + 1 + np.arange(self.M)
        return self.load.mean[c], np.sqrt(np.diag(self.load.cov))[c]
