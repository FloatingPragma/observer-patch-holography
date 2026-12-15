"""Count the supply, junction and guide on the small occupied reference."""

import numpy as np
from scipy.linalg import block_diag, expm

from . import law, many, store


def audit(name, n, offset=0.):
    """Explicit occupations of two spins per rail and a parking slot.

    Exactly one pair of modes couples to the colour high flag. No assumption
    about a resonance or its target energy enters the coupling.
    """
    u = law.light()
    e = block_diag(u, u)
    bare = law.operator(store.ORIGIN, offset=offset)
    h = block_diag(e.conj().T @ bare @ e, np.zeros((1, 1)))
    i, j, initial = {
        "add": (4, 0, (2, 3, 4)),
        "hole": (2, 4, (2, 3)),
        "promote": (2, 0, (2, 3)),
    }[name]
    y = h.copy()
    y[i, j] = y[j, i] = store.GAIN
    parked = np.zeros_like(y)
    parked[i, i] = store.displacement(n)
    k = len(initial)
    words = many.basis(5, k)
    start = np.zeros(len(words))
    start[words.index(initial)] = 1
    guide, battery, joint = (many.lift(z, k) for z in (h, parked, y+parked))
    stop = expm(-1j*store.STOPS*joint) @ start

    def change(a):
        return float(np.vdot(stop, a @ stop).real-np.vdot(start, a @ start).real)

    success = float(sum(abs(x)**2 for w, x in zip(words, stop, strict=True) if j in w))
    return dict(range=n, success=success, guide=change(guide), battery=change(battery),
                coupling=change(joint-guide-battery), residual=change(joint))
