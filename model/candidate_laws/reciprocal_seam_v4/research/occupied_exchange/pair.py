"""Release the earlier strict write on the same three holders under fixed contacts."""

from math import hypot, sin

import numpy as np

from ...dynamics import RATE as G, PHASE_DENOMINATOR as DEN
from ...source import check_chart
from ..free_records.box import cli
from ..release.study import source, trace
from .nine import SIGNS

STOPS = (0, 1, 2, 4, 6, 13, 22, 37, 131, 314)


def model(s, sign, price):
    # Fluxes point away from 0. At a cut the far side contains only weak singles.
    forward = np.asarray(s.fluxes)
    lower = np.array([[3 * int(w[1] == 5), 3 * int(w[0] != 5)] for w in s.words])
    upper = np.array([[3 * int(w[1] == 4), 3 * int(w[0] != 4)] for w in s.words])
    assert np.array_equal(forward, lower)
    if price == "electric":
        d = lower**2
    elif price == "mean":
        d = (lower**2 + upper**2) / 2
    elif price == "residue":
        d = ((lower + upper) // 3) ** 2
    else:
        raise ValueError("unknown price")
    k = np.zeros((len(s.words),) * 2)
    for j, (a, b) in enumerate(s.edges):
        for i, w in enumerate(s.words):
            r = sign if w[s.owners.index(a)] and w[s.owners.index(b)] else 1
            k[i, i] += abs(r) * G
            k[i, s.swaps[j, i]] -= r * G
    return k, np.diag(d.sum(axis=1) / DEN)


def compare(s, v, sign, price):
    k, d = model(s, sign, price)
    e, u = np.linalg.eigh(k + d)
    dual = [s.words.index(tuple(9 - x if x else 0 for x in w)) for w in s.words]
    near = np.array([w[2] != 0 for w in s.words])
    at_zero = np.array([w[0] != 0 for w in s.words])
    rows = []
    for t in STOPS:
        z = u @ (np.exp(-1j * t * e)[:, None] * (u.T @ v))
        p = abs(z[:, 0]) ** 2
        minus = abs(z - z[dual]) ** 2 / 4
        odd = minus.sum(axis=0)
        total = float(np.vdot(z[:, 0], (k + d) @ z[:, 0]).real)
        np.testing.assert_allclose(
            total, np.vdot(v[:, 0], (k + d) @ v[:, 0]), atol=1e-11, rtol=0
        )
        rows.append(
            dict(
                count=t,
                odd=float(odd[0]),
                flipped=float(odd[1]),
                copied=float(sum(odd[2:])),
                adjacent_odd=float(minus[near, 0].sum()),
                at_zero=float(p[at_zero].sum()),
                price=total,
            )
        )
    return rows


def probe(delta, opposite=True):
    """A held 16–12 comparison, fixed Y for the opposite setting."""
    a = delta
    b = -delta if opposite else delta
    d0 = ((3 + a) ** 2 + b * b) / (2 * DEN)
    d1 = (a * a + (3 + b) ** 2) / (2 * DEN)
    h = np.diag([d0, d1]) + G * np.ones((2, 2))
    e, u = np.linalg.eigh(h)
    launch = np.array([1, -1]) / np.sqrt(2)
    omega = hypot(2 * G, delta / 18 if opposite else 0)
    times = [1, 2, 4, 8, 13, 37]
    v = u @ (np.exp(-1j * np.outer(e, times)) * (u.T @ launch)[:, None])
    loss = abs(v[0] + v[1]) ** 2 / 2
    predicted = [((d0 - d1) * sin(t * omega / 2) / omega) ** 2 for t in times]
    np.testing.assert_allclose(loss, predicted, atol=1e-12, rtol=0)
    return dict(
        delta=delta,
        opposite=opposite,
        gap=float(e[1] - e[0]),
        counts=times,
        measured_loss=loss.tolist(),
        predicted_loss=predicted,
    )


def read(mounted=False):
    chart = check_chart(mounted)
    s, v = source()
    registered = trace("v4", max(STOPS))
    return dict(
        source=chart,
        counts=list(STOPS),
        registered_odd=registered[list(STOPS), 0].tolist(),
        fixed={
            price: {key: compare(s, v, r, price) for key, r in SIGNS.items()}
            for price in ("electric", "mean", "residue")
        },
        probes=[probe(d, b) for d in (0, 1, 3) for b in (True, False)],
    )


if __name__ == "__main__":
    cli(read, __file__)
