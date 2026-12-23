import numpy as np


def survival_curve(world, months):
    """Kaplan-Meier survival at 0..months after diagnosis."""
    t, died = world.survival()
    out = [1.0]
    for m in range(1, months + 1):
        at_risk = (t >= m).sum()
        out.append(out[-1] * (1 - ((t == m) & died).sum() / max(at_risk, 1)))
    return np.array(out)


def mean_survival(world, mask=None):
    """Mean months lived within the window (everyone is followed past it)."""
    t, _ = world.survival()
    t = np.minimum(t, world.s.params.window)
    return t[mask].mean() if mask is not None else t.mean()


def switching(world):
    """How restless treatment is. Courses cut short by death are left out."""
    s, years, switches, courses, short, back = world.s, 0, 0, 0, 0, 0
    for i in range(s.n_patients):
        end = world.death_month[i] + 1 if world.death_month[i] >= 0 else s.months
        d = np.sort(world.given[s.arrival[i]:end, i], 1)
        cut = np.flatnonzero((d[1:] != d[:-1]).any(1)) + 1
        years += len(d) / 12
        switches += len(cut)
        starts = np.r_[0, cut]
        courses += len(cut)                                  # courses that ended in a switch
        short += (np.diff(starts) < 3).sum()
        for k in range(2, len(starts)):                      # left a treatment, soon came back to it
            back += (d[starts[k]] == d[starts[k - 2]]).all() and starts[k] - starts[k - 1] <= 6
    return dict(switches_per_year=switches / years, short_courses=short / max(courses, 1),
                bounced_back=back / max(switches, 1))
