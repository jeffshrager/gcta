"""Every parameter of the simulation lives here. Time unit: 1 cycle = 1 month.
Tumor loads and kill/growth rates are natural-log units (rates per month)."""
from dataclasses import dataclass, asdict
from types import SimpleNamespace



@dataclass
class Twists:
    """Ways to make the world hostile to GCTA. All off by default; the locked disease is untouched."""
    p_mirage: float = 0.0       # chance a new drug that is not good is a mirage: scans improve, the tumor does not
    mirage_rate: float = 0.35   # apparent shrinkage per month on a mirage, undone at the same rate afterwards
    mirage_targeted: bool = False  # mirages fool the scan only if the main clone carries their target
    either_or: bool = False     # drugs work only on clones with exactly ONE of two markers


@dataclass
class Params:
    # --- Time and arrivals
    arrival_months: int = 120        # patients and drugs arrive during this period
    followup_months: int = 60        # everybody is then followed at least this long
    patients_per_month: float = 8.0
    window: int = 36                 # survival is measured within this many months of diagnosis

    # --- Markers and tumors
    n_markers: int = 12
    n_assayable_at_start: int = 8    # the rest exist, but no test for them exists yet
    marker_prev_low: float = 0.10
    marker_prev_high: float = 0.50
    max_founder_clones: int = 4
    clone_slots: int = 8             # founders + escapees
    clone_flip_p: float = 0.12       # chance each marker differs between a subclone and the founder
    load_sd: float = 0.4             # spread of log load at diagnosis (mean 0)
    growth_mean: float = 0.15        # median untreated clone growth per month
    growth_sd: float = 0.35          # lognormal spread of growth
    cure_log_size: float = -7.0      # clones smaller than this are gone
    frailty_sd: float = 0.5          # hidden from every regime

    # --- Drugs
    n_standard_drugs: int = 3        # approved everywhere at month 0
    n_new_drugs_at_start: int = 5
    new_drugs_per_month: float = 0.25
    p_good: float = 0.15             # rest are mediocre; 0.25 is the optimistic case
    p_harmful: float = 0.20
    p_claim_right: float = 0.7       # chance a new drug's claimed target is its real one (0 = no claims made)
    good_effect: float = 0.32        # kill per month when the target marker is present
    mediocre_effect: float = 0.06
    effect_sd: float = 0.25          # lognormal spread
    standard_effect: float = 0.09    # untargeted kill of the standard drugs
    standard_tolerance: float = 0.08 # share of a standard drug's kill a clone shrugs off per month on it
    tox_mean: float = 0.12           # baseline toxicity intensity per month
    tox_harmful: float = 0.60
    tox_marker_extra: float = 0.30   # added when the hidden toxicity marker is present
    tox_lasting: float = 0.10        # share of each month's toxicity that becomes permanent
    resist_low: float = 0.01         # monthly chance a treated clone throws off an escapee
    resist_high: float = 0.20
    escape_fraction: float = 0.02    # size of an escapee relative to its parent
    first_month_effect: float = 0.5  # share of its kill a drug delivers in the month it is (re)started
    max_drugs_at_once: int = 2

    # --- Death: monthly hazard = exp(frailty) * (exp(a + b*logload) + c*(toxicity + permanent damage))
    hazard_a: float = -4.5
    hazard_b: float = 1.3
    hazard_tox: float = 0.05

    # --- Measurement
    load_noise: float = 0.20
    load_floor: float = -3.0         # below this the scan shows nothing
    ps_noise: float = 5.0
    marker_detect_fraction: float = 0.10  # a clone's markers show up only above this share
    marker_retest_months: int = 3
    new_assays_per_month: float = 1 / 30

    # --- Usual care
    progression_rise: float = 0.5    # rise in log load above the nadir that counts as progression

    asdict = asdict

    # What a regime may know. Everything else above is hidden truth.
    PUBLIC = ("n_markers", "max_drugs_at_once", "load_noise", "load_floor",
              "marker_retest_months", "progression_rise")

    def public(self):
        return SimpleNamespace(**{k: getattr(self, k) for k in self.PUBLIC})
