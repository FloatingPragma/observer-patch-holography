"""Test an extra conserved central impulse from exchanging two hands. See HAND_SOURCE.md."""
import json
from typing import NamedTuple

import numpy as np

from . import balance, charge_clock
from .latency import packet
from .law import BOOKINGS
from .load_signal import Visits


class Panel(NamedTuple):
    name: str
    donors: np.ndarray
    adjacent: list
    residual: np.ndarray
    precision: np.ndarray
    receiver: int


def measurements(key, meter="paired"):
    """Read each home's outward sum after each write. No links, loop predictions or signs."""
    info, _, _, _, opening, closing, *_ = packet(key)
    visits = Visits(key)
    donors, _ = charge_clock.routes(visits, visits.T)
    D = balance.design(info)[0]
    change = np.asarray(visits.ends)-info["initial_loads"]
    if meter == "paired":
        y = closing.copy()
        y[:-1] = (closing[:-1]+opening[1:])/2
        precision = np.full(visits.T, 2./9)
        precision[-1] = 1./9
    elif meter == "closing":
        y = closing
        precision = np.full(visits.T, 1./9)
    elif meter == "opening":
        y = opening[1:]
        precision = np.full(visits.T-1, 1./9)
    else:
        raise ValueError("unknown electric reader")
    return Panel(key, donors[:len(y)], info["partners"], y @ D.T-change[:len(y)],
                 precision, len(D)-1)


def independent(p):
    """Select homes using the design only. Exclude shared meters or source bits."""
    n = p.donors.shape[1]
    forbidden = [set(row) for row in p.adjacent]
    for home, row in enumerate(p.donors.T):
        for other in set(row):
            forbidden[other].add(home)
            forbidden[home].add(other)
    moved = p.donors != np.arange(n)
    leverage = (p.precision @ moved.cumsum(0)).round(8)
    order = sorted(range(n), key=lambda h: (-leverage[h], h))
    selected, skip = [], set()
    for i in order:
        if i not in skip and leverage[i] > 0:
            selected.append(i)
            skip.update(forbidden[i])
    return selected


def segment(p, home):
    """Compress reports from the arrival until the next hand replacement."""
    starts = np.flatnonzero(p.donors[:, home] != home)
    return np.column_stack([np.add.reduceat(x, starts)
                            for x in (p.precision*p.residual[:, home], p.precision)])


def chains(panels, local=False):
    """One row per independent home. Pad short histories with unobserved transitions."""
    if local:
        for p in panels:
            if (p.receiver in p.adjacent[0] or np.any(p.donors[:, 0] == p.receiver)
                    or np.any(p.donors[:, p.receiver] == 0)):
                raise ValueError("shared noise or crossing")
    data = [segment(p, h) for p in panels for h in ([0, p.receiver] if local else independent(p))]
    width = max(map(len, data))
    return np.stack([np.pad(d, ((0, width-len(d)), (0, 0))) for d in data])


def evidence(data, left, right=None):
    """Lower bound on log L(0)/L(lambda) over closed intervals of nonnegative lambda."""
    lo = np.atleast_1d(left).astype(float)
    hi = lo if right is None else np.atleast_1d(right).astype(float)
    if lo.shape != hi.shape or np.any((lo < 0) | (lo > hi)):
        raise ValueError("invalid impulse range")
    log_gain = np.zeros(len(lo))
    # Sort so that finished chains can be dropped, their remaining mass is one.
    rows = data[np.argsort(-(data[:, :, 1] > 0).sum(axis=1))]
    probs = np.ones((len(lo), len(data), 1))
    for k in range(1, data.shape[1]+1):
        m = int((rows[:, k-1, 1] > 0).sum())
        if not m:
            break
        r, w = rows[:m, k-1].T
        states = np.arange(-k, k+1)
        p = probs[:, :m]
        probs = np.zeros((len(lo), m, 2*k+1))
        probs[:, :, :-2] += p*.25
        probs[:, :, 1:-1] += p*.5
        probs[:, :, 2:] += p*.25
        a = states*r[:, None]
        b = states**2*w[:, None]
        peak = np.divide(a, b, where=b != 0, out=np.zeros_like(a))
        trial = np.clip(peak, lo[:, None, None], hi[:, None, None])
        power = trial*(a-.5*b*trial)
        # Normalize each chain separately after each observation.
        best = power.max(axis=2)
        probs *= np.exp(power-best[:, :, None])
        norm = probs.sum(axis=2)
        if np.any(norm <= 0):
            raise ArithmeticError("lost all paths")
        log_gain -= (best+np.log(norm)).sum(axis=1)
        probs /= norm[:, :, None]
    return log_gain


LIMIT = np.log(1000.)
MARGIN = 1.e-6


def exclude(data, tail=2., depth=11):
    """Cover the continuous range. Bound the infinite tail by maximizing each emission."""
    last = float(evidence(data, tail, np.inf)[0])
    if last < LIMIT+MARGIN:
        return None
    scale = np.sum(data[:, :, 1]*np.arange(1, data.shape[1]+1)**2)/8
    # A path's log likelihood has second derivative no smaller than -8*scale.
    # Bound by its chord, then take the mixture with Holder's inequality.
    left, right = np.array([0.]), np.array([tail])
    a, b = evidence(data, [0., tail])
    low, high = np.array([a]), np.array([b])
    for step in range(depth+1):
        keep = np.minimum(low, high)-scale*(right-left)**2 < LIMIT+MARGIN
        if not keep.any():
            raise ArithmeticError("lost the zero-impulse reference")
        left, right, low, high = (s[keep] for s in (left, right, low, high))
        if step == depth:
            break
        mid = (left+right)/2
        value = np.concatenate([evidence(data, mid[i:i+32]) for i in range(0, len(mid), 32)])
        left, right = np.r_[left, mid], np.r_[mid, right]
        low, high = np.r_[low, value], np.r_[value, high]
    return float(max(right))


def summary(panels, local=False):
    data = chains(panels, local)
    n = np.arange(1, 21)
    gains = evidence(data, 5/(6*n))
    upper = exclude(data)
    return dict(homes=len(data), arrivals=int((data[:, :, 1] > 0).sum()), ceiling=upper,
                character_scores=gains.tolist(), rejected=n[gains >= LIMIT+MARGIN].tolist())


def run():
    def selected(level=2, meter="paired"):
        return [measurements(f"L{l}-{s}", meter) for l, s in BOOKINGS if l == level]
    full = selected()
    return dict(L2=summary(full), shorter=summary([p for p in full if p.name != "L2-6093"]),
                receivers=summary(full, True), L1=summary(selected(1)),
                closing=summary(selected(meter="closing")), opening=summary(selected(meter="opening")))


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
