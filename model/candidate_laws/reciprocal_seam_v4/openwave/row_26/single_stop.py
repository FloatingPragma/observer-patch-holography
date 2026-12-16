"""Three moments of a real signed launch from just the E path at one stop."""

from functools import cache
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

from . import mark_dates as d

OUT = Path(__file__).with_suffix(".json")
CASES = (
    ("earlier", ((-30, 1),)),
    ("centre", ((0, 1),)),
    ("later", ((30, 1),)),
    ("narrow", ((0, 1),)),
    ("split", ((-30, 1 / sqrt(2)), (30, 1 / sqrt(2)))),
    ("overlap_plus", ((0, 1), (6, 0.75))),
    ("overlap_minus", ((0, 1), (6, -0.75))),
)
RIMS = (1 / 4, 3 / 8, 1 / 2)


@cache
def forms(size):
    """Time origin at the first complete tap cell, open ends outside the packet."""
    _, F, _, L = d.forms(size + 16)
    size += 16
    R, S = d.hermitian(F), d.hermitian(-1j * F)
    x = np.arange(size) // 2 - (size - 4) // 4
    P = np.kron(np.eye(size // 2), np.array([[1, 1j], [-1j, -1]]) / 2)
    D = x[:, None] * (S - np.eye(size)) * x[None, :] + P * x
    K = 4 * S @ R
    T = L @ R + R @ L
    V = 2 * (D @ R + R @ D) - K + S
    return np.stack((K, T, V))[:, 8:-8, 8:-8]


def settings(h):
    """Count, X, and a rotating axis. Each piece is its expected score matrix."""
    i, j = np.nonzero(np.triu(abs(h) > 0, 1))
    assert np.all(j - i <= 4)
    phase = np.exp(1j * pi * (i - j) / 6)
    rotate = h[i, j].imag / phase.imag
    x = h[i, j].real - rotate * phase.real
    n = len(h)
    yield csr_matrix(np.diag(h.diagonal()))
    for z in (x, rotate * phase):
        upper = csr_matrix((z, (i, j)), shape=(n, n))
        yield upper + upper.conj().T


@cache
def panels(size):
    return [tuple(settings(m)) for m in forms(size)]


def measure(packet):
    """All attempts, no joint comparisons with D. Rows by moment, columns by setting."""
    p = 1 / (1 + np.vdot(packet, packet).real)
    return dict(
        blank=float(p),
        scores=[
            [float(p * np.vdot(packet, part @ packet).real) for part in panel]
            for panel in panels(len(packet))
        ],
    )


def decode(records, stamp, n=d.N):
    k, t, v = np.sum(records["scores"], axis=1) / records["blank"]
    m = -n * k
    return np.array([m, stamp * m + t, (stamp**2 + n**-2) * m + 2 * stamp * t - v / n])


def required(moments, r):
    """Fixed-volume area loss times eta, as a fraction of the blank horizon."""
    m, e, p = moments
    return (e - sqrt(1 - r * r) * (p + m / 4)) / (2 * r)


def packet(idx, g, stop):
    terms = np.stack([d.evolution(stop)[j] for j in idx], axis=1)
    return sqrt(pi) * (terms[:, :, 0] * g) @ terms[:, :, 1].T


def signs(idx, g):
    # Independent two-pair scan, including the one-cell derivative guard.
    dates = np.arange(idx[0] - 1, idx[-1] + 2)
    p, mean = d.marks.launch(idx, g, dates, d.marks.blank())
    h2 = d.marks.read(d.N, p, d.marks.probabilities(p, mean)["agree"])
    s = d.marks.ORIGIN + dates / d.N
    return np.array([pi / d.N * (h2 @ s**k) for k in range(3)])


def trial(name, pieces):
    width = 1 / 160 if name == "narrow" else 1 / 80
    idx, g = d.source(width, pieces)
    appointments = []
    for stop in d.STOPS:
        raw = measure(packet(idx, g, stop))
        stamp = d.marks.ORIGIN + stop / d.N
        measured = decode(raw, stamp)
        b = 1 / raw["blank"] - 1
        losses = [required(measured, r) for r in RIMS]
        appointments.append(
            dict(
                stop=stop,
                records=raw,
                moments=measured.tolist(),
                eta_times_fraction=losses,
                minimum_eta_one_side=losses[0] / (RIMS[0] ** 2 * b),
            )
        )
    return dict(
        name=name,
        width=width,
        pieces=pieces,
        appointments=appointments,
        independent_scan=signs(idx, g).tolist(),
    )


def report():
    return dict(
        scope="Prepared real signed v4 releases. Only E is read. The scan is a separate control. Area fractions are targets.",
        sweeps_per_unit=d.N,
        rims=RIMS,
        rows=[trial(*case) for case in CASES],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
