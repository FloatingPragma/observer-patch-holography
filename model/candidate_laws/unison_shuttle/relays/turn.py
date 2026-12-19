"""Circulation contrasts and controls at fresh first-slot decisions."""

from hashlib import sha256
import json

import numpy as np
from scipy.special import logsumexp

from . import ring
from .read import SEEDS, HERE

LAM = np.ravel(np.array([[1], [-1]]) * 2.0 ** -np.arange(13))


def mixture(t, src, sign, weights, missing):
    increments = []
    stats = []
    if len(t):
        first = np.r_[0, 1 + np.flatnonzero((t[1:] != t[:-1]) | (src[1:] != src[:-1]))]
        s = sign[first]
        assert np.array_equal(np.repeat(s, np.diff(np.r_[first, len(t)])), sign)
        ticks = t[first]
    else:
        first = ticks = s = np.array([], dtype=int)
    for w in weights:
        value = s * np.add.reduceat(w, first)
        stats.append([float(value.sum()), float(value @ value)])
        for rate in LAM:
            charge = np.log(2) - np.logaddexp(0, -2 * rate * value)
            logs = np.bincount(ticks, weights=charge, minlength=65)
            if missing is not None:
                logs = np.logaddexp(np.log(1 / 16), np.log(15 / 16) + logs)
                if missing:
                    logs = np.pad(logs, (0, max(0, missing + 1 - len(logs))))
                    logs[missing] = np.log(1 / 16)
            increments.extend((logs[:65].sum(), logs.sum()))
    return dict(
        sources=len(ticks),
        contrasts=stats,
        log_e=float(logsumexp(increments) - np.log(len(increments))),
    )


def readout(z):
    return z[:, 0].imag * 0.4 - z[:, 1].imag * 0.6


def complex_pair(x):
    return x[:, ::2] + 1j * x[:, 1::2]


def compare(T, data, minimum):
    keep = data["d"] >= minimum
    t, src, g, s, c = (data[key][keep] for key in ("t", "src", "gamma", "s", "current"))
    now = complex_pair(data["now"][keep])
    ok = t < T
    out = dict(
        count=len(t),
        missing=int((~ok).sum()),
        same=mixture(t, src, s, [g * readout(now)], None),
    )
    missing = T if out["missing"] else 0
    k = np.array([1 / 9, -1 / 6])
    reference = now[ok] * np.exp(1j * data["prior"][keep][ok, None] * k)
    after = complex_pair(data["after"][keep][ok])
    for key, a in (("absent", 0), ("specified", 1), ("reverse", -1)):
        remove = (c + (a - 1) * g * s / 2)[ok]
        tested = after * np.exp(-1j * remove[:, None] * k)
        weights = [g[ok] * readout(z) for z in (tested, tested * reference.conj())]
        out[key] = mixture(t[ok], src[ok], s[ok], weights, missing)
    return out


def run():
    histories = {}
    for seed in SEEDS:
        T, data = ring.load(seed)
        histories[seed] = [compare(T, data, k) for k in range(4)]
    return dict(
        loops=sha256((HERE / "loops.json").read_bytes()).hexdigest(),
        family=float(np.log(80 / 0.01)),
        joint=float(np.log(280 / 0.01)),
        histories=histories,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))
