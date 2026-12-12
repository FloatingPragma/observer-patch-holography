"""Independent packet propagation, joint detector and ordered two-time control."""

from itertools import product
import json
import cmath
import math
from fractions import Fraction as Q

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry.rates.residual import (
    read as m,
)


class Extension:
    """One finite continuation for an independent contact-path calculation."""

    def __init__(self, extra):
        p, C, A = m.r.pump.chart()
        K = np.array(C * A.inv() * C.T, float)
        if extra:
            ix = np.nonzero(np.array(p["right"]) < 0)[0]
            K[np.ix_(ix, ix)] += 6 / len(ix)
        lam, U = np.linalg.eigh(K)
        keep = lam > 1e-9
        U = U[:, keep]
        lam = lam[keep]
        self.w = 2 * np.arcsin(np.sqrt(lam) / 6)
        self.rate = 3 * np.sin(self.w)
        self.scale = np.sqrt(36 * self.rate)
        self.static = 1 - U[7] @ U[7]
        self.unit = U[7] / self.scale
        self.tilt = (1 - lam / 36) / self.rate
        self.mode = U.T @ np.array(C[:, 0] - C[:, 1], float).ravel()
        self.mark = U.T @ np.array(C[:, 8], float).ravel()
        # Both outward middle slots and the first slot at 1374.
        self.taps = U[[130, 104, 33, 29]] * np.array([[-1], [1], [1], [1]])
        self.zero = -self.taps @ U[7]
        self.fields = self.taps * (1 - 1j * np.tan(self.w / 2)) * self.scale / 2
        self.blank = 0.5

    def arms(self, x, y, sign, initial, final, theta=0, last=math.pi / 6):
        phase = y * self.mode
        start = (
            x * self.mode + sign * self.mark - phase / 6 + 1j * self.tilt * phase
        ) / self.scale
        out = []
        for a, b in product((0, 1), repeat=2):
            z = start.copy()
            amp = cmath.exp(1j * b * theta)
            for turn, i, j in [(initial, 0, a), (math.pi / 6, a, b), (last, b, final)]:
                shift = (i - j) * self.unit
                amp *= cmath.exp(1j * np.imag(shift @ z.conj()))
                amp *= np.cos(turn / 2) if i == j else 1j * np.sin(turn / 2)
                z += shift
                amp *= cmath.exp(-1j * j * (self.static - 2 * self.blank) / 108)
                z *= np.exp(-1j * self.w)
            out.append((amp, z))
        a, z = map(np.array, zip(*out))
        gram = z.conj() @ z.T
        d = gram.diagonal().real / 2
        M = np.outer(a.conj(), a) * np.exp(gram - d[:, None] - d[None, :])
        return M, z

    def panel(self, x, y, sign, initial, theta, copy=False):
        banks = []
        for q in (0, 1):
            M, z = self.arms(x, y, sign, initial, q, theta)
            if copy:
                # the path index runs over 00, 01, 10, 11
                M = M * np.equal.outer([0, 1, 0, 1], [0, 1, 0, 1])
            # Quadrature entry between coherent packets times their overlap.
            w = z @ self.fields.T
            E = w[None, :, :] + w.conj()[:, None, :] - q * self.zero
            paired = E[:, :, :2] * E[:, :, 2:]  # subtract the common vacuum contraction
            reads = np.concatenate((E, paired), axis=2)
            banks.append(
                [M.sum().real, *np.sum(reads * M[:, :, None], axis=(0, 1)).real]
            )
        n, yes = map(np.array, banks)
        assert abs(n[0] + yes[0] - 1) < 1e-12
        return np.array([yes[0], *yes[1:3], *(n + yes)[1:]])

    def phase_pair(self, sign, last, weight=1, reverse=False):
        # Weyl product on slot zero at times three and four. Use the
        # vacuum contraction in the selected order. Products need not commute.
        t = np.array([0.17, -0.09])
        fields = self.fields[2] * np.stack([np.ones_like(self.w), np.exp(-1j * self.w)])
        if reverse:
            fields, t = fields[::-1], t[::-1]
        pilot = self.mark * np.exp(-3j * self.w) / self.scale
        direct = 2 * np.real(fields @ pilot)
        transfer = (
            2 * np.real(fields @ (self.unit * np.exp(-1j * self.w))) + self.zero[2]
        )
        contraction = (fields * t[:, None]) @ (fields * t[:, None]).conj().T
        loss = np.trace(contraction) / 2 + contraction[0, 1]
        qsum = 0j
        for q in (0, 1):
            M, z = self.arms(-38, -114, sign, math.pi / 6, q, 0.9, last=last)
            m = z @ (t @ fields)
            arg = (
                m[None, :]
                + m.conj()[:, None]
                + t @ (weight * q * transfer - q * self.zero[2] - sign * direct)
            )
            qsum += np.sum(M * np.exp(1j * arg - loss))
        return qsum


def test_replay():
    assert m.run() == json.loads((m.HERE / "readings.json").read_bytes())


@pytest.mark.parametrize("extra", [True, False])
def test_marks(extra):
    ext = Extension(extra)
    data = m.run()
    source = [
        (t * (a / 3 + b), -2 * t * a, float(w) / 2)
        for a, b, w in m.r.pump.MIX
        for t in (-1, 1)
    ]
    nuisance = [(1, 3, 0.7), (7, -11, 0.3)]

    def decode(bank):
        answer = []
        for first in (0, math.pi):
            samples = np.array(
                [
                    sum(
                        w * ext.panel(x, y, sign, first, h * math.pi / 2)
                        for x, y, w in bank
                    )
                    for h in range(4)
                ]
            )
            v = [m.harmonic(a) for a in samples.T]
            assert max(map(abs, v[3:5])) < 1e-12
            # Independent outside detector using two commuting field slots.
            for i in (0, 1):
                assert abs(v[5 + i] + v[0] / 171) < 1e-12
                assert abs(v[7 + i] + v[1 + i] / 171) < 1e-12
            answer.append(
                [(v[i + 5], v[i + 7], samples[:, i + 3].mean()) for i in range(2)]
            )
        for i in (0, 1):
            u, v = answer[0][i], answer[1][i]
            assert abs(v[0] / u[0] + cmath.exp(1j * float(m.r.COMM))) < 1e-11
            a, b = m.decode(u, v)
            for j, k in ((a, "T2"), (b, "T3")):
                assert abs(j - float(Q(data["stations"][i][k]))) < 1e-11
        return np.array([[z - w * y for w, z, y in row] for row in answer])

    values = []
    for sign in (1, -1):
        decode(nuisance)
        values.append(decode(source) - decode([(0, 0, 1)]))
    first, second = (values[0] - values[1]) / 2
    delta = second + cmath.exp(1j * float(m.r.COMM)) * first
    for i, z in enumerate(delta):
        lo, hi = data["stations"][i]["exterior_only"]
        assert lo < abs(z) < hi

    copied = np.array(
        [ext.panel(-38, -114, 1, math.pi, k * math.pi / 2, copy=True) for k in range(4)]
    )
    assert max(abs(m.harmonic(row)) for row in copied.T) < 1e-12
    for sign in (1, -1):
        a = ext.phase_pair(sign, math.pi / 6)
        assert abs(a - ext.phase_pair(sign, 0)) < 1e-12
        assert abs(a - ext.phase_pair(-sign, math.pi / 6)) < 1e-12
        assert abs(a - ext.phase_pair(sign, math.pi / 6, reverse=True)) > 1e-4
        assert abs(a - ext.phase_pair(sign, math.pi / 6, weight=0)) > 1e-6
        assert abs(a - ext.phase_pair(sign, math.pi / 6, weight=-1)) > 1e-6


def test_clock_copies():
    # All 128 clock orders, including correlations between the slots.
    impulses, forecast = m.clock_offsets(False)
    rows = np.array(
        [
            [
                sum(x * y[j] for x, y in zip(order, impulses, strict=True))
                for j in (0, 1, 3, 4)
            ]
            for order in product((0, 1), repeat=7)
        ],
        dtype=object,
    )
    for k, expected in enumerate(forecast):
        x, y = rows[:, 2 * k], rows[:, 2 * k + 1]
        assert (x * y).mean() - x.mean() * y.mean() == expected
        assert m.harmonic([expected] * 4) == 0
