"""Sum all pairs of order histories with the four displacements kept in order."""

import cmath
from fractions import Fraction as Q
import itertools
import json
import math

from model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry.rates.contact import (
    read as r,
)


def paths(src, sign, variance, corr, comm, last=1, erase=False):
    angle = math.pi / 12

    def amp(hist):
        total = 1
        for before, after, orient in zip(
            (0, *hist), (*hist, 1), (1, 1, last), strict=True
        ):
            total *= (
                math.cos(angle) if before == after else 1j * orient * math.sin(angle)
            )
        return total

    total = 0j
    for a, b, c, d in itertools.product((0, 1), repeat=4):
        if erase and (a, b) != (c, d):
            continue
        phase = 0
        i = j = 0
        for di, dj in ((-c, 0), (0, -d), (0, b), (a, 0)):
            phase -= comm * (i * dj - j * di) / 2
            i += di
            j += dj
        visibility = math.exp(-variance * (i * i + 2 * corr * i * j + j * j) / 5832)
        for x, y, w in src:
            for t in (-1, 1):
                phi = phase - t * (i * x + j * (x + y) / 3) / 54 + j * sign * r.P
                total += (
                    amp((a, b))
                    * amp((c, d)).conjugate()
                    * visibility
                    * w
                    / 2
                    * cmath.exp(1j * phi)
                )
    assert abs(total.imag) < 1e-13 and 0 < total.real < 1
    return total.real


def write(src, *args, **kwargs):
    return (paths(src, -1, *args, **kwargs) - paths(src, 1, *args, **kwargs)) / 2


def test_order_and_sign():
    data = json.loads((r.HERE / "readings.json").read_text())
    src = [(Q(m, 3) + n, -2 * Q(m), w) for m, n, w in r.pump.MIX]
    blank = [(Q(0), Q(0), Q(1))]
    for age in data["ages"]:
        for variance, corr in ((3.1, 0.52), (6, 0.8), (10.9, 0.99)):
            args = variance, corr, float(r.COMM)
            on = write(src, *args)
            off = write(blank, *args)
            for name, y in (
                ("blank_write", off),
                ("occupied_write", on),
                ("contrast_write", on - off),
            ):
                lo, hi = age[name]
                assert lo < y < hi
            assert abs(write(src, *args, last=-1) + on) < 1e-14
            assert abs(write(src, *args, erase=True)) < 1e-14
            assert abs(write(src, variance, corr, 0)) < 1e-14
        src = r.advance(src)


def test_contact():
    assert r.run() == json.loads((r.HERE / "readings.json").read_text())


def test_mode_evolution():
    # Independent replay. Use electric writes in the real quadrature and
    # explicitly propagate and overlap the four coherent packets.
    import numpy as np

    p, C, A = r.pump.chart()
    K = np.array(C * A.inv() * C.T, dtype=float)
    lam, U = np.linalg.eigh(K)
    keep = lam > 1e-9
    lam, U = lam[keep], U[:, keep]
    theta = 2 * np.arcsin(np.sqrt(lam) / 6)
    rate = 3 * np.sin(theta)
    e = U[r.CONTACT, :]
    static = 1 - e @ e
    mode = U.T @ np.array(C[:, 0] - C[:, 1], float).ravel()
    mark = U.T @ np.array(C[:, r.PILOT], float).ravel()
    scale = np.sqrt(36 * rate)
    var = 9 * np.sum(lam * e**2 / rate)
    corr = 9 * np.sum(lam * e**2 * np.cos(theta) / rate) / var
    assert 3 < var < 11 and 0.5 < corr < 1

    def readout(x, y, sign):
        G = y * mode
        z = (x * mode + sign * mark - G / 6 + 1j * (1 - lam / 36) * G / rate) / scale
        states = []
        weights = []
        for a, b in itertools.product((0, 1), repeat=2):
            packet = z.copy()
            amp = 1 + 0j
            for j, (old, new) in enumerate(((0, a), (a, b), (b, 1))):
                dz = (old - new) * e / scale
                amp *= np.exp(1j * np.imag(dz @ packet.conj()))
                amp *= np.cos(np.pi / 12) if old == new else 1j * np.sin(np.pi / 12)
                packet += dz
                if j < 2:
                    amp *= np.exp(-1j * new * (static - 1) / 108)
                    packet *= np.exp(-1j * theta)
            states.append(packet)
            weights.append(amp)
        M = np.array(states)
        gram = M.conj() @ M.T
        v = gram.diagonal().real / 2
        return np.real(np.conj(weights) @ np.exp(gram - v[:, None] - v) @ weights)

    source = [(Q(m, 3) + n, -2 * Q(m), w) for m, n, w in r.pump.MIX]
    for age in range(3):
        for sign in (-1, 1):
            expected = paths(source, sign, var, corr, float(r.COMM))
            found = sum(
                float(w) * readout(t * float(x), t * float(y), sign) / 2
                for x, y, w in source
                for t in (-1, 1)
            )
            assert abs(expected - found) < 1e-12
        source = r.advance(source)
