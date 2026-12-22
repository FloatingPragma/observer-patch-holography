"""Specify the local parity and closed-loop comparisons on the same balanced word."""

from dataclasses import dataclass

import numpy as np

from .....reader import Band
from ..settling.contact import Report
from ..settling.experiment import Setting, contrast
from ..settling.phase import SHORT_RADIUS, allowance, predicted, send
from ..settling.words import BALANCED, MAX_WORD, STRENGTH
from .law import generator, profile
from .reader import LABELS, POWER, intervals, settings


def rates(length, drift=False):
    """Known to the emitter. Neither clock comparison receives the tick lengths."""
    ticks = (.011, .0095, .0125, .01, .012, .009)
    if drift:
        ticks = (.0107, .0111, .0094, .0124, .0099, .0114)
    return ticks[:length]


def hands(net, final, repair, face, background, ticks, *, settled=False):
    """Change one parity or change one additional neighbouring slot."""
    q = final[0].counter
    if len(ticks) != len(face) or not all(0 < t <= .0125 for t in ticks):
        raise ValueError("Invalid clock settings")
    durations = dict(zip(face, ticks, strict=True))
    shared = background+background[net.neighbours].mean(axis=1)
    balanced = BALANCED if q > 0 else MAX_WORD ^ BALANCED
    ordinary = final[0].word if settled else balanced
    preparations = {"base": (Report(q, ordinary),)*len(final),
                    "reverse": (Report(q, MAX_WORD ^ ordinary),)*len(final)}
    result = {}
    for key in settings(face, settled):
        x, i, name, y, j = key
        kind = "base" if y < 0 else "source"
        if name in preparations:
            reports = preparations[name]
        else:
            reports = list(final)
            if name == "mate":
                reports[x] = Report(q, ordinary ^ (2 << i))
            else:
                for z in net.neighbours[x]:
                    reports[z] = Report(q, ordinary ^ (3 << i))
        difference = contrast(net, reports, repair, Setting(x, i, kind, y, j))
        sign = -1 if name == "reverse" else 1
        # Orient both reports from negative to positive mixing energy.
        local = sign*difference-2*repair.coupling*abs(q)*STRENGTH[i]*shared[x]
        result[key] = durations[x]*local
    return result


def entries(h):
    """Use ordered electric words and the symmetric/antisymmetric pairs."""
    if h.shape != (LABELS, LABELS) or not np.isrealobj(h):
        raise ValueError("The chosen settings cover a real loop block")
    out = {(0, j): float(h[j, j]-h[0, 0]) for j in range(1, LABELS)}
    for step in (1, 2):
        for j in range(LABELS):
            i = (j+step) % LABELS
            plus, minus = np.zeros(LABELS), np.zeros(LABELS)
            plus[[i, j]] = 1.
            minus[[i, j]] = [1., -1.]
            out[step, j] = float((plus @ h @ plus-minus @ h @ minus)/2)
    return out


@dataclass(frozen=True)
class Trial:
    matter: dict
    field: dict
    block: np.ndarray
    tick: float


def prepare(net, final, repair, kernel, face, source, winding, ticks, *, settled=False):
    if set(face).intersection(source):
        raise ValueError("The two faces must have distinct sites")
    background = profile(net, (source, winding))
    hand = hands(net, final, repair, face, background, ticks, settled=settled)
    word = final[0].word if settled else BALANCED
    h = ticks[0]*generator(net, final, repair, kernel, face, background, word)
    return Trial(hand, entries(h), h, ticks[0])


def envelopes(phases, *, subdivisions=None):
    """Allow every compatible fit, including sampling and rounding."""
    if subdivisions is None:
        return {key: predicted(value, power=POWER) for key, value in phases.items()}
    error = 2*subdivisions*allowance(.008, SHORT_RADIUS)+1e-12
    return {key: Band(value-error, value+error) for key, value in phases.items()}


def checked(phases):
    """Read the actual ideal cosine and sine sequences through the public reader."""
    return intervals({key: send(value, power=POWER) for key, value in phases.items()})
