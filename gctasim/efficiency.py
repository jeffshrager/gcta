"""Patient efficiency: how many patients does it take to learn, and to benefit?

These measures judge every regime by the same rule. They may use the truth, because
they are never shown to a regime."""
import numpy as np
from scipy.stats import norm

SURE = 0.975


class Watcher:
    """Follows one regime's ADA, noting when its evidence settles each good drug: the month
    it becomes SURE that the drug beats the average standard drug in patients who truly
    have the drug's target."""

    def __init__(self, scenario):
        self.s, self.sure = scenario, {}
        rng = np.random.default_rng(0)
        self.people = rng.random((200, scenario.params.n_markers)) < scenario.prevalence

    def __call__(self, ada, month):
        s = self.s
        if month % 3 or not ada.D:
            return
        standard = np.arange(s.params.n_standard_drugs)
        for d in np.flatnonzero(s.drug_kind == "good"):
            if d in self.sure or d >= ada.D:
                continue
            mk = self.people[self.people[:, s.target[d]]].astype(float)
            mk[:, s.assay_month > month] = np.nan
            v = ada.versus([d], mk, standard)[0].mean(0)
            if norm.cdf(-(v @ ada.load.mean) / np.sqrt(v @ ada.load.cov @ v)) > SURE:
                self.sure[d] = month


def patients_on(world, drug, until=None):
    """Patients who ever took a drug (up to a month), and their months on it."""
    g = (world.given[:until] == drug).any(2)
    return g.any(0).sum(), g.sum()


def reach(world, first=0, last=None):
    """Of the patient-months in which some existing good drug would hit most of the tumor,
    the share in which the patient was on such a drug. Uses each tumor as diagnosed."""
    s = world.s
    good = np.flatnonzero(s.drug_kind == "good")
    share = np.exp(s.clone_size) / np.exp(s.clone_size).sum(1, keepdims=True)
    hits = np.einsum("nc,ncd->nd", share, s.clone_markers[:, :, s.target[good]].astype(float)) > 0.5
    could = did = 0
    for m in range(first, last or s.params.arrival_months):
        here = np.flatnonzero((s.arrival <= m) & ((world.death_month < 0) | (world.death_month >= m)))
        ok = hits[here] & (s.drug_month[good] <= m)
        on = (world.given[m, here][:, :, None] == good).any(1)
        could += ok.any(1).sum(); did += (ok & on).any(1).sum()
    return did / could if could else np.nan


def summary(world, watcher=None):
    s = world.s
    new = np.arange(s.n_drugs) >= s.params.n_standard_drugs
    # drugs with at least three years in which to be tested
    fair = np.flatnonzero(new & (s.drug_month <= s.params.arrival_months - 36))
    good, duds = [d for d in fair if s.drug_kind[d] == "good"], [d for d in fair if s.drug_kind[d] != "good"]
    bad = [d for d in duds if s.drug_kind[d] == "harmful"]
    half = s.params.arrival_months // 2
    out = dict(patients_per_dud=np.mean([patients_on(world, d)[0] for d in duds]) if duds else np.nan,
               patients_per_harmful=np.mean([patients_on(world, d)[0] for d in bad]) if bad else np.nan,
               reach_first_half=reach(world, 0, half), reach_second_half=reach(world, half))
    if watcher is not None:
        found = [d for d in good if d in watcher.sure]
        out.update(good_drugs=len(good), good_found=len(found),
                   treated_to_find=np.mean([patients_on(world, d, watcher.sure[d])[0] for d in found]) if found else np.nan,
                   diagnosed_to_find=np.mean([((s.arrival >= s.drug_month[d]) & (s.arrival < watcher.sure[d])).sum()
                                              for d in found]) if found else np.nan,
                   found_per_1000=1000 * len(found) / s.n_patients)
    return out
