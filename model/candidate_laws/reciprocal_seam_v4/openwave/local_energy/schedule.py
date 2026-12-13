"""Two finite launches with identical word responses and different field gains."""

from math import pi

import numpy as np
from scipy.special import roots_hermitenorm
import sympy as sp

from ...research.free_records.box import cli
from ...source import check_chart
from ..joint_field.vacuum import G, CHI, J, modes
from .patch import PATCH
from .reach import matrices

SOURCE = (5, 21)
PRIME = 1000003


def shifted(c, k):
    # Free electric history with E(2)=0 and E(3)=-K e. Prepare E(0),magnetic(0).
    q = k[:, c.index[SOURCE]]
    step = 2 * sp.eye(k.rows) - k
    p = step * q
    prev = step * p - q
    return p, p - prev


def sample(x):
    chart, positions, _, _, _, _, lift, _, _ = modes()
    var = float(lift[positions[x]] @ lift[positions[x]])
    assert 0 < var < 13
    a, b = roots_hermitenorm(48)
    w = np.sqrt(G**2 + ((np.sqrt(var) * a + 1.5) / 36) ** 2)
    final = (G * np.sin(w) / w) ** 2
    exposure = (G / w) ** 2 * (1 - np.sin(2 * w) / (2 * w)) / 2
    return dict(
        edge=list(chart.seams[positions[x]]),
        variance=var,
        transfer=float(np.average(final, weights=b)),
        exposure=float(np.average(exposure, weights=b)),
        magnetic_slope=float(np.average(final - 2 * exposure, weights=b)),
    )


def limits():
    upper = sp.Rational(22, 7)
    variation = (upper / 4) ** 2 * (13 + sp.Rational(9, 4)) / 1296 / 15
    # Lower bound 3.14 for the exposure, upper bound 22/7 for the slope.
    exposure = sp.Rational(1, 2) - sp.Rational(100, 314) - variation
    slope = 2 / upper - sp.Rational(1, 2) - 7 * variation
    assert exposure > sp.Rational(181, 1000) and slope > sp.Rational(132, 1000)
    return dict(exposure=str(exposure), magnetic_slope=str(slope))


def rank(c, k):
    # Pick 26 columns spanning the transverse range via exact modular rank.
    # One chart, both contact histories measured from -1 to 24 inclusive.
    a = np.array(
        [
            [int(v.p) * pow(int(v.q), -1, PRIME) % PRIME for v in row]
            for row in k.tolist()
        ],
        dtype=np.int64,
    )
    axes = [c.index[s] for s in PATCH]
    w = a[:, axes]
    cols = [w]
    for _ in range(12):
        cols.append(a @ cols[-1] % PRIME)
    basis = np.hstack(cols)
    z = np.zeros_like(basis)
    prev, now = np.hstack((basis, z)), np.hstack((z, basis))
    rows = [prev[axes]]
    for _ in range(25):
        rows.append(now[axes])
        prev, now = now, (2 * now - a @ now - prev) % PRIME
    m = np.vstack(rows).copy()
    assert m.shape == (52, 52)
    det = 1
    for i in range(52):
        r = next(j for j in range(i, 52) if m[j, i])
        if r != i:
            m[[i, r]] = m[[r, i]]
            det = -det
        v = int(m[i, i])
        det = (det * v) % PRIME
        m[i] = (m[i] * pow(v, -1, PRIME)) % PRIME
        m[i + 1 :] = (m[i + 1 :] - m[i + 1 :, i, None] * m[i]) % PRIME
    assert det
    return det


def read(mounted=False):
    info = check_chart(mounted)
    c, d, k, _ = matrices()
    a, b = (c.index[e] for e in PATCH)
    e, magnetic = shifted(c, k)
    assert (d * e).is_zero_matrix and (d * magnetic).is_zero_matrix
    history = []
    for _ in range(5):
        assert not e[a] and not e[b]
        history.append([str((e - magnetic)[a]), str((e - magnetic)[b])])
        magnetic = magnetic - k * e
        e = e + magnetic
    assert e[a] == -sp.Rational(322, 105705) and e[b] == sp.Rational(1, 35235)
    expected = sp.Rational(history[0][0])
    assert expected == -e[a] and all(row == ["0", "0"] for row in history[1:])
    records = [sample(i) for i in (0, 1)]
    assert abs(G - pi / 4) < 1e-15 and J == 3 and CHI == 1 / 108
    assert 2 * expected * sp.Rational(181, 36000) > sp.Rational(3, 100000)
    return dict(
        manifest=info["manifest_sha256"],
        archive=info["archive_sha256"],
        signed_drive=list(SOURCE),
        prior=history[0],
        zero_counts=[0, 1, 2, 3, 4],
        control_at_five=[str(e[a]), str(e[b])],
        prime=PRIME,
        determinant=rank(c, k),
        lower=limits(),
        first=records,
        signed_gain=2 * CHI * J * float(expected) * records[0]["exposure"],
    )


if __name__ == "__main__":
    cli(read, __file__)
