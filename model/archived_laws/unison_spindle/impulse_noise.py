"""Limits on a reciprocal field from Spindle's electric records."""
from dataclasses import dataclass
import json

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq
from scipy.special import log_ndtr, logsumexp

from ..unison_loom import balance, surface
from . import charged_flight as cf, hand_routes, null_current

HAND = 5/12
FILTERS = (1, 2)


@dataclass
class Panel:
    data: np.ndarray
    covariance: np.ndarray
    pointer: np.ndarray
    paths: list


def observations(key):
    """Use the same eight apertures and full contrast as the incoming current."""
    info, tape, signs = cf.delivery(key)
    history = hand_routes.trace(info, signs)
    frame = surface.frame(info)
    reports = surface.forcing(info, tape, frame)
    k, alpha = frame["k"], frame["alpha"]
    d = dict(close=tape["close"] @ frame["P"],
             opening=(tape["lo"]+tape["hi"])/2 @ frame["P"],
             loop=balance.H*k*reports["g"], j=reports["j"], k=k, alpha=alpha)
    blocks = null_current.blocks(key, d)
    data = np.column_stack([y for y, _ in blocks])
    base = np.zeros((data.size, data.size))
    start = 0
    for y, v in blocks:
        for i in range(start, start+y.shape[1]):
            base[i::len(k), i::len(k)] = v
        start += y.shape[1]
    pointer = np.diag(np.tile(k**2/(12*alpha), len(data)))
    paths = [history.rows(t) @ frame["P"] for t in range(len(data))]
    return Panel(data.ravel(), base, pointer, paths)


@dataclass
class Filter:
    power: int
    weights: np.ndarray
    loss: float
    log_tail: float

    @property
    def raw(self):
        return float(-.5*np.log1p(-self.weights).sum()-self.loss)

    def allowance(self, action):
        """Log of an expectation bound. The public action here is six epsilon."""
        if not 0 <= action <= 1:
            raise ValueError("outside the action interval")
        ratio = (self.power*action)**2
        core = -.5*np.log1p((ratio-1)*self.weights**2).sum()
        return float(np.logaddexp(core, self.log_tail))


def filters(panel, pointer=True, hands=True):
    """Diagonalize the proposed extra covariance in native noise units."""
    extra = panel.pointer.copy() if pointer else np.zeros_like(panel.covariance)
    slices = []
    pos = 0
    for paths in panel.paths:
        end = pos+paths.shape[1]
        cut = slice(pos, end)
        slices.append(cut)
        if hands:
            extra[cut, cut] += HAND**2*(paths.T @ paths)
        pos = end
    if pos != len(panel.data):
        raise ValueError("incomplete schedule")
    d, q = eigh(extra, panel.covariance, driver="gvd")
    if d.min() < -1.e-10:
        raise ArithmeticError("negative kick variance")
    d = np.maximum(0., d)
    squares = (panel.data @ q)**2
    result = []
    for power in FILTERS:
        w = d/(power**2+d)
        loss = .5*float(w @ squares)
        tails = []
        if hands:
            # The Fourier Gaussian after tilting by native noise only.
            tilt = (q*(w/(1+w))) @ q.T
            for paths, cut in zip(panel.paths, slices, strict=True):
                variance = HAND**2*np.sum((paths @ tilt[cut, cut])*paths, axis=1)
                if np.any(variance < -1.e-10):
                    raise ArithmeticError("invalid Fourier covariance")
                tails.extend(log_ndtr(-np.pi/2/np.sqrt(np.maximum(variance, 1.e-16))))
        log_tail = np.log(2)+logsumexp(tails)-.5*np.log1p(-w*w).sum()
        result.append(Filter(power, w, loss, float(log_tail)))
    return result


def pooled(histories):
    """Product across independent preparations, arithmetic mean over filters."""
    groups = list(zip(*histories, strict=True))

    def score(action):
        terms = [sum(f.raw-f.allowance(action) for f in group) for group in groups]
        return float(logsumexp(terms)-np.log(len(groups)))

    def upper(threshold):
        if score(1) <= threshold:
            return 1.
        if score(0) >= threshold:
            return 0.
        return float(brentq(lambda a: score(a)-threshold, 0., 1.))

    matched = [sum(f.raw-f.allowance(1/f.power) for f in group) for group in groups]
    return dict(count=sum(len(f.weights) for f in groups[0]), matched=matched,
                primitive=score(1.), half=score(.5), quarter=score(.25),
                upper20=upper(np.log(20)), upper40=upper(np.log(40)))


def same_write(key):
    """Control using only measurements within each write, without the pointer floor."""
    info, tape, signs = cf.delivery(key)
    a = hand_routes.trace(info, signs)
    _, _, flux, _, _, _, opening, closing, loops, force = balance.observations(info, tape, signs)
    residual = closing-opening+loops @ force.T-flux
    v = 6*np.eye(len(force))+3*balance.ALPHA*force @ force.T
    basis = surface.frame(info)["P"]
    cov = basis.T @ v @ basis
    for t, row in enumerate(residual):
        paths = a.rows(t) @ basis
        if len(paths):
            yield Panel(row @ basis, cov, np.zeros_like(cov), [paths])


def report():
    trials = {}
    local = []
    for key in cf.bookings():
        panel = observations(key)
        trials[key] = dict(both=filters(panel), pointer=filters(panel, hands=False),
                           hands=filters(panel, pointer=False))
        local.extend(filters(x, pointer=False) for x in same_write(key))
    return dict(by_history={k:pooled([r["both"]]) for k,r in trials.items()},
                combined={k:pooled([r[k] for r in trials.values()])
                          for k in ("both", "pointer", "hands")}, same_write=pooled(local))


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
