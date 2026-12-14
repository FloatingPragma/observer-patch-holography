"""Undriven two-station beat and its signed transfer on five Level 4 holders."""

from hashlib import sha256
import json
from math import asin, ceil, cos, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import schur

from ..row_26 import contact_clock, full_branches, pair_beat, stationary_pair

OUT = Path(__file__).with_suffix(".json")
ALPHA, BETA = (asin((5 + s * sqrt(5)) / 8) for s in (-1, 1))
ANGLES = (ALPHA, pi - ALPHA, BETA, BETA - ALPHA)
EPS = pair_beat.EPS
UNIT = 10**10


def trials():
    reference, odd, (a, b), _ = contact_clock.prepare()
    _, _, y = contact_clock.c.score_clock.launches()
    psi, erased = stationary_pair.launch()
    return b @ a, dict(
        reference=reference, odd=odd, Y=np.outer(y, y) / 10, psi=psi, erased=erased
    )


def bank():
    # Restore the repeated eigenvalue in the calibrated 21-multiplet bank.
    small, full = [
        json.loads(m.OUT.read_bytes()) for m in (full_branches.base, full_branches)
    ]
    z = (
        np.array([complex(*r["z"]) for r in small["witness"] + full["witness"]])
        / small["witness_unit"]
    )
    z[full["double"]] = -1
    return z


def delays(omega):
    """A positive stop lottery with one exact notch per rounded nuisance gap."""
    z = bank()
    dist = np.abs(np.angle(z[:, None] * z[None, :].conj() * np.exp(-1j * omega)))
    assert ((dist < 1e-9) | (dist > 0.003)).all()
    weights = np.ones(1)
    for d in np.unique(dist[dist > 0.003].round(9)):
        k = ceil(pi / (2 * d))
        q = 1 / (1 - cos(k * d))
        assert 0 <= q <= 1 and k <= 524
        part = np.zeros(2 * k + 1)
        part[0] = part[-1] = q / 2
        part[k] = 1 - q
        weights = np.convolve(weights, part)
    return weights


def records(f, cases, last):
    """All equal-sign probabilities. Positive lag, first reader on rows."""
    t, u = schur(f, output="complex")
    z = t.diagonal()
    assert np.linalg.norm(f @ u - u * z) < 1e-11
    angle = np.angle(z[:, None] * z[None, :].conj())
    lines, idx = np.unique(angle.round(13), return_inverse=True)
    phase = np.exp(1j * np.outer(np.arange(last + 1), lines))
    signs = [u.conj().T @ (sign[:, None] * u) for sign in pair_beat.signs()]
    for key, rho in cases.items():
        assert np.linalg.norm(f @ rho - rho @ f) < 1e-11
        r = u.conj().T @ rho @ u
        tab = np.zeros((len(lines), 2, 2), complex)
        for i, s in enumerate(signs):
            run = (s @ r + r @ s) / 2
            for j, y in enumerate(signs):
                np.add.at(tab[:, i, j], idx.ravel(), (run * y.T).ravel())
        raw = (phase @ tab.reshape(-1, 4)).reshape(-1, 2, 2)
        assert abs(raw.imag).max() < 1e-10
        yield key, (1 + EPS * raw.real) / 2


def score(p, omega, weights):
    """Negative lags use the opposite station order on fresh copies."""
    m = len(weights) // 2
    c = (2 * p[: m + 1] - 1) / EPS
    both = np.concatenate([c[m:0:-1].transpose(0, 2, 1), c])
    wave = weights * np.exp(-1j * np.arange(-m, m + 1) * omega)
    return 2 * np.einsum("n,nij->ij", wave, both)


def pack(v):
    return np.rint(UNIT * np.asarray(v)).astype(np.int64).tolist()


def read():
    f, cases = trials()
    masks = [delays(a) for a in ANGLES]
    stops = [len(x) // 2 for x in masks]
    checks = [0, 1, 2, 7, max(stops)]
    rows = {}
    for key, p in records(f, cases, max(stops)):
        lines = []
        for omega, w in zip(ANGLES, masks, strict=True):
            a = score(p, omega, w)
            assert abs(a - a.conj().T).max() < 1e-10
            lines.append([a[0, 0].real, a[1, 1].real, a[0, 1].real, a[0, 1].imag])
        rows[key] = dict(equal=pack(p[checks]), lines=pack(lines))
    files = [stationary_pair.OUT, full_branches.OUT, full_branches.base.OUT]
    return dict(
        source_sha256={p.name: sha256(p.read_bytes()).hexdigest() for p in files},
        stations=[291, 290],
        unit=UNIT,
        epsilon=EPS,
        angles=pack(ANGLES),
        max_sweeps=stops,
        checks=checks,
        arms=rows,
        proper_tick_ratio=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
