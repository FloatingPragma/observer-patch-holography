"""The first central gap on the signed ten, including higher electric prices."""

from hashlib import sha256
from pathlib import Path

import numpy as np

from . import escape as e

# (largest squared cut sum, launch ceiling in ten-thousandths of 108 H4,
#  multiplier in trillionths, tested probability in units of 1e-16).
LADDER = (
    (12, 130050, 2200, 60000),
    (13, 142000, 22000, 30000000),
    (14, 160150, 38, 2500),
    (16, 171000, 6400, 30000000),
    (17, 201000, 920, 5000000),
    (20, 291000, 320, 8000000),
    (29, 0, 0, 2000000000),
)
UNIT = 10**16


def path(layers):
    """The vacancy pair is unordered. A visit to two vacancies is an identity."""
    choices = {(0, 11): [[(0, 11)]]}
    for t in range(12):
        for k in layers[t % 4]:
            moved = {}
            for pair, paths in choices.items():
                if (k in pair) != (k + 1 in pair):
                    target = tuple(sorted(i + (i == k) - (i == k + 1) for i in pair))
                    moved[target] = paths
            for dest, paths in moved.items():
                choices[dest] = choices.get(dest, []) + paths
        # Only uniqueness matters. Keep at most two witnesses per pair.
        choices = {p: [h + [p] for h in v[:2]] for p, v in choices.items()}
        assert ((5, 6) in choices) == (t >= 10)
    (result,) = choices[5, 6]
    return result


def prepare(data, spaces, ids):
    """Read the fourth price before release, on separate copies."""
    w, stride, codes, cuts = data
    original = np.flatnonzero((spaces == np.arange(1, 11)).all(1)).item()
    launch = ids[original].ravel()
    v = np.zeros((1260, 5, 162), complex)
    rows = np.flatnonzero((w[:, 0] == 0) & (w[:, 11] == 0))
    v[rows.searchsorted(launch), 0, np.arange(162)] = 1
    six = np.kron(np.eye(6), [(-1) ** sum(a) for a in e.m.LAYOUTS]).T / np.sqrt(27)
    # Mixed swaps change the weak position. Swapping two adjacent colours
    # within this middle triple is odd on the fixed launch tensor.
    switched = w[launch].copy()
    switched[:, [5, 6]] = switched[:, [6, 5]]
    targets = codes.searchsorted(switched @ stride)
    swap = (targets[:, None] == launch).astype(np.int64)
    swap[(switched[:, 5] == 1) & (switched[:, 6] == 1)] *= -1
    np.testing.assert_array_equal(swap @ swap, np.eye(162))
    np.testing.assert_array_equal(swap @ six, -six)
    electric = (cuts[launch] ** 2).sum(1)
    at_minimum = np.flatnonzero(electric == 12)
    assert len(at_minimum) == 8 and electric.min() == 12
    assert all(swap[i, i] == -1 or electric[swap[i].argmax()] >= 13 for i in at_minimum)
    # Lower comparison for 10^4 times 108 H4, using pi > 3.1415.
    h = np.diag(10000 * electric) + 27 * 31415 * (np.eye(162, dtype=np.int64) - swap)
    return v, six, h


def propagate(layers, trail):
    """Only the unique route contributes. Do not measure or renormalize it."""
    data, spaces, ids = e.m.sector(12)
    w, stride, codes, cuts = data
    v, six, h = prepare(data, spaces, ids)
    swaps, d = e.projection()
    turns = [(np.eye(5) + s - 1j * (np.eye(5) - s)) / 2 for s in swaps]
    hops = []
    for t, (a, b) in enumerate(trail[:-1]):
        ix = np.flatnonzero((w[:, a] == 0) & (w[:, b] == 0))
        words = w[ix]
        f = cuts[ix]
        v *= np.exp(-1j * (f**2).sum(1) / 108)[:, None, None]
        for k in layers[t % 4]:
            vacancies = sum(j in (a, b) for j in (k, k + 1))
            if vacancies == 0:
                e.m.gate(k, (words, stride, codes[ix], f), turns)(v)
            elif vacancies == 1:
                assert (k in (a, b)) != (k in trail[t + 1])
                # The occupied order stays unchanged when a vacancy hops.
                q = np.asarray(e.m.Q)
                price_change = (f[:, k] + q[words[:, k + 1]] - q[words[:, k]]) ** 2 - f[
                    :, k
                ] ** 2
                g = e.m.RATE
                det = price_change / 216
                omega = np.hypot(g, det)
                v *= (np.exp(-1j * (g + det)) * 1j * g * np.sin(omega) / omega)[
                    :, None, None
                ]
                hops.append([t + 1, k, int(abs(price_change).max())])
    assert len(hops) == 10 and max(row[2] for row in hops) == 27
    # The last matching leaves both vacancies fixed.
    assert trail[-2:] == [(5, 6), (5, 6)] and layers[-1] == [5]
    floor = (f**2).sum(1)
    neutral = f[:, 5] == 0
    assert neutral.sum() == 400 and (floor[neutral].min(), floor[neutral].max()) == (
        12,
        46,
    )
    return hops, v, neutral, floor, d @ v, six, h


def frequency_form(b):
    """Two relative phases for each input pair, as in escape.tomography."""
    n = b.shape[1]
    i, j = np.triu_indices(n, 1)
    g = b.conj().T @ b
    single = g.diagonal().real
    base = (single[i] + single[j]) / 2
    p, plus, quarter = [
        np.rint(UNIT * x).astype(np.int64)
        for x in (single, base + g.real[i, j], base - g.imag[i, j])
    ]
    real = np.diag(2 * p)
    imag = np.zeros_like(real)
    real[i, j] = real[j, i] = 2 * plus - p[i] - p[j]
    imag[i, j] = p[i] + p[j] - 2 * quarter
    imag[j, i] = -imag[i, j]
    return real, imag


def certify(b, h, t, k, c):
    """Check positivity up to a 2e-14 additive correction using integer products."""
    a, z = frequency_form(b)
    eye = np.eye(len(h), dtype=np.int64)
    a += 2 * k * (h - t * eye) - 2 * c * eye
    factor = np.linalg.cholesky((a + 1j * z) / (2 * UNIT))
    x, y = [
        np.rint(p * 10**14).astype(np.int64).astype(object)
        for p in (factor.real, factor.imag)
    ]
    # Exact real and imaginary residuals in units of 1e-28.
    scale = 10**28 // (2 * UNIT)
    u = a.astype(object) * scale - x @ x.T - y @ y.T
    v = z.astype(object) * scale - y @ x.T + x @ y.T
    bound = max((abs(u) + abs(v)).sum(1))
    assert bound < 2 * 10**14
    return dict(rows=len(b), ceiling_1e4=t, multiplier_1e12=k, lower_1e16=c - 200)


def rival(alt, neutral, price):
    """An exploratory near-null preparation, kept fixed by integer rounding."""
    small = alt[neutral & (price <= 28)]
    x = np.eye(162)[54] - np.linalg.pinv(small, rcond=1e-9) @ small[:, 54]
    x /= np.linalg.norm(x)
    z = np.rint(10**8 * x.real) + 1j * np.rint(10**8 * x.imag)
    coefficients = [[int(i), int(z[i].real), int(z[i].imag)] for i in np.flatnonzero(z)]
    vec = z / np.linalg.norm(z)
    return dict(
        coefficients=coefficients,
        through_28=float(np.linalg.norm(small @ vec) ** 2),
        through_29=float(np.linalg.norm(alt[neutral & (price <= 29)] @ vec) ** 2),
    )


def read(mounted=False):
    chart = e.m.route(12, mounted)
    manifest = e.m.source(mounted)[0]["manifest_sha256"]
    trail = path(chart["layers"])
    hops, v, neutral, price, alt, six, h = propagate(chart["layers"], trail)
    high = alt[neutral & (price > 12)]
    b = high @ six
    bank = e.tomography(b)
    e.certify(bank, 23500000)
    tests = {
        str(q): certify(alt[neutral & (price <= q)], h, t, k, c)
        for q, t, k, c in LADDER
    }
    return dict(
        manifest=manifest,
        **chart,
        escape_sha256=sha256(
            Path(e.__file__).with_suffix(".json").read_bytes()
        ).hexdigest(),
        vacancy_route=[list(r) for r in trail],
        hops=hops,
        six_higher=dict(trillionths=bank, extremes=e.analyse(b)["extremes"]),
        gap=e.analyse(v.reshape(-1, 162) @ six)["extremes"],
        higher=certify(high, h, 0, 0, 4600000000),
        ladder=tests,
        rival=rival(alt, neutral, price),
    )


if __name__ == "__main__":
    e.cli(read, __file__)
