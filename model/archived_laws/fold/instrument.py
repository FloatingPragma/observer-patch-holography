"""Calibrated reversible command and signed, two-column detector for Fold."""

from decimal import Decimal
from functools import lru_cache
from math import isfinite, pi, sin, sqrt
from numbers import Integral, Real

import numpy as np
from scipy.linalg import expm

from ...cosmology import PIXEL_AREA
from .frames import R, move, opposite, ports, turns

P = float(PIXEL_AREA)
phi = (1 + sqrt(5)) / 2
gain = 4096
blank = tuple(tuple(int(i == j) * gain for i in range(13)) for j in (0, 1))


def _coefficients():
    """Integer coefficients of 1 and phi in the twelve generators."""
    unit = np.zeros((12, 13, 13), dtype=np.int64)
    far = np.zeros_like(unit)
    for i, ring in enumerate(R):
        outer = tuple(opposite[j] for j in ring)
        for m, row, step in ((unit, ring, 1), (far, outer, 2)):
            for k, j in enumerate(row):
                m[i, row[(k + step) % 5], j] = 1
                m[i, row[(k - step) % 5], j] = -1
        unit[i, 12, :12], unit[i, :12, 12] = 1, -1
    return unit, far


# The integer pair defines the infinitesimal response over Z[φ]. D is only
# its numerical evaluation for finite pulses. See the precision control.
A0, A1 = _coefficients()
D = A0 + phi * A1
for _array in (A0, A1, D):
    _array.setflags(write=False)


def _real(value):
    if not isinstance(value, (Real, Decimal)):
        raise ValueError("Expected a finite real command parameter")
    x = float(value)
    if not isfinite(x):
        raise ValueError("Expected a finite real command parameter")
    return x


def _strengths(v):
    values = tuple(v)
    if len(values) != 12:
        raise ValueError("Expected exactly twelve port strengths")
    return tuple(map(_real, values))


@lru_cache(maxsize=64)
def _pulse(strengths, t):
    # All marked charts use the same 24 signed local axes at a given hold.
    return expm(t * np.einsum("i,ijk->jk", strengths, D))


def act(v, column, t):
    """Evaluate a real command numerically on a real or complex probe."""
    return _pulse(_strengths(v), _real(t)) @ column


@lru_cache(maxsize=128)
def _read(frame, strengths, setting):
    local = tuple(strengths[i] for i in frame)
    probes = np.eye(13)[:, [frame.index(0), frame.index(1)]]
    columns = act(local, probes, setting - phi)
    return tuple(tuple(map(int, row)) for row in np.rint(gain * columns.T))


def expose(frame, v, setting):
    """Read ports 0 and 1 of the marked chart in the measuring home's frame."""
    frame = tuple(frame)
    if not all(isinstance(i, Integral) for i in frame) or frame not in turns:
        raise ValueError("Expected a proper cell turn")
    return _read(frame, _strengths(v), _real(setting))


def calibration():
    """Decode a pair of aligned probe columns as (marked axis, sign)."""
    table = {
        expose(ports, sign * axis, P): (i, sign)
        for i, axis in enumerate(np.eye(12))
        for sign in (-1, 1)
    }
    if len(table) != 24 or blank in table:
        raise ValueError("Signed calibration commands are indistinguishable")
    return table


def _brackets():
    # phi^2 = 1 + phi. All products have small integer entries.
    assert np.array_equal(D, A0 + phi * A1), (
        "Pulse generator differs from its coefficients"
    )
    for a in (A0, A1):
        assert np.array_equal(a, -a.transpose(0, 2, 1))
    for i in ports:
        x, y = A0[i], A1[i]
        z = y @ A1 - A1 @ y
        c0 = x @ A0 - A0 @ x + z
        c1 = x @ A1 - A1 @ x + y @ A0 - A0 @ y + z
        # [D_i,D_j] = D(v) with v the angular part of column j of D_i.
        u, v = x[:12, :12].T, y[:12, :12].T
        p, q = A0.reshape(12, -1), A1.reshape(12, -1)
        assert np.array_equal(c0.reshape(12, -1), u @ p + v @ q)
        assert np.array_equal(c1.reshape(12, -1), u @ q + v @ p + v @ q)


def _turns():
    """Generate every proper relabeling by opposed strengths on the two poles."""
    have = {ports}
    angle = 2 * pi / 5
    pulses = set()
    for i in ports:
        # See PROBES.md for the Fourier identity exp(t*(D_opp-D_i))=S.
        perm = list(ports)
        for ring in (R[i], tuple(opposite[j] for j in R[i])):
            for j, k in enumerate(ring):
                perm[k] = ring[(j + 1) % 5]
        perm = tuple(perm)
        shift = np.eye(13, dtype=int)[:, (*perm, 12)]
        square = shift @ shift
        pole = opposite[i]
        assert np.array_equal(A0[pole] - A0[i], shift.T - shift)
        assert np.array_equal(A1[pole] - A1[i], square.T - square)
        mask = np.eye(12)[pole] - np.eye(12)[i]
        result = act(mask, np.eye(13), angle / sin(angle))
        assert np.max(abs(result - shift)) < 1e-12
        pulses.add(perm)
    for _ in range(3):
        have |= {tuple(g[i] for i in p) for p in have for g in pulses}
    assert have == set(turns)
    for g in turns:
        k = list(g) + [12]
        for part in (A0, A1):
            assert np.array_equal(part[list(g)][:, k][:, :, k], part)


def check():
    """Certify the gain bins at the standard hold. The other angle test is numerical."""
    from flint import arb, arb_mat, ctx

    _brackets()
    _turns()
    with ctx.workprec(160):
        golden = (1 + arb(5).sqrt()) / 2
        delta = arb(str(PIXEL_AREA)) - golden
        rows = (
            arb_mat(A0.reshape(12, -1).tolist())
            + arb_mat(A1.reshape(12, -1).tolist()) * golden
        )
        assert (rows * rows.transpose()).det() > 0
        # The equal push has no angular part. By the bracket identity
        # it is central. Its coupling to the last slot is nonzero.
        equal = A0.sum(axis=0)
        assert not A1.sum(axis=0).any() and not equal[:12, :12].any()
        assert np.all(equal[12, :12] == 12)
        # [D(a), D_j] has coefficient vector (sum_i a_i D_i)[:12,j].
        # Restrict a to the first eleven ports. A positive Gram determinant
        # rules out every further independent central direction.
        angular = arb_mat(A0[:11, :12, :12].reshape(11, -1).tolist())
        angular += arb_mat(A1[:11, :12, :12].reshape(11, -1).tolist()) * golden
        assert (angular * angular.transpose()).det() > 0
        # Keep a conservative integer lower bound before conversion to float.
        margin = 500_000_000
        words = set()
        for i in ports:
            m = arb_mat(A0[i].tolist()) + arb_mat(A1[i].tolist()) * golden
            for sign in (-1, 1):
                v = sign * np.eye(12)[i]
                exact = (m * (sign * delta)).exp()
                measured = np.rint(gain * act(v, np.eye(13), P - phi))
                for j, k in np.ndindex(13, 13):
                    gap = arb(1) / 2 - abs(gain * exact[j, k] - int(measured[j, k]))
                    assert gap > 0
                    margin = min(
                        margin, int((gap * 10**9).lower().floor().unique_fmpz())
                    )
                word = expose(ports, v, P)
                assert word == tuple(tuple(map(int, measured[:, j])) for j in (0, 1))
                assert all(col[-1] == sign * 53 for col in word)
                words.add(word)
                for f in turns:
                    assert tuple(move(x, f, ports) for x in expose(f, v, P)) == word
                    assert tuple(move(x, f, ports) for x in expose(f, v, phi)) == blank
    assert len(words) == 24 and words == calibration().keys()
    return dict(
        words=len(words),
        turns=len(turns),
        brackets=144,
        dimension=12,
        centre=1,
        checked_bins=24 * 13**2,
        margin_floor=margin / 10**9,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run calibration with assertions enabled")
    print(check())
