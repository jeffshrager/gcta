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
