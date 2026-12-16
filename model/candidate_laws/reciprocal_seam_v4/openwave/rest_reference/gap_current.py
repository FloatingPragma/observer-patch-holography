"""Test rest by a reserved local crossing rate on the eight-site guide."""

import json
from itertools import combinations
from pathlib import Path

import numpy as np

from . import spatial_gap as g

OUT = Path(__file__).with_suffix(".json")


def period(sector, ix):
    # All odd-numbered sites have partners in each layer, except the far end.
    a, b = [sector._generator(layer)[np.ix_(ix, ix)] for layer in sector.layers]
    d = np.diag(a).real
    np.testing.assert_allclose(d[1:7], np.diag(b)[1:7], rtol=0, atol=1e-13)
    return next(n for n in (2, 4, 6) if max(abs(d[n:] - d[:-n])) < 1e-12)


def trial(u, n):
    j = np.arange(-1, 7)
    winds = j // n
    rays = np.eye(n)[j % n] * (-1.0) ** (winds * (n // 2))[:, None]
    rows = u[1 : n + 1]
    m = rows @ rays
    dm = rows @ (1j * winds[:, None] * rays)
    current = 1j * m.conj().T @ dm
    np.testing.assert_allclose(m.conj().T @ m, np.eye(n), rtol=0, atol=1e-13)
    np.testing.assert_allclose(current, current.conj().T, rtol=0, atol=1e-13)
    eig, v = np.linalg.eig(m)
    gap, i, j = min(
        (abs(np.angle(eig[i] / eig[j])), i, j) for i, j in combinations(range(n), 2)
    )
    assert (gap < 1e-12) == (n == 4)
    sub = np.linalg.qr(v[:, [i, j]])[0]
    speeds, rotate = np.linalg.eigh(sub.conj().T @ current @ sub)
    flowing = sub @ rotate

    def shoot(x):
        # Truncate to the two entries at the cut and normalize that launch.
        launch = np.zeros(8, complex)
        launch[n : n + 2] = (rays @ x)[n : n + 2]
        weight = np.vdot(launch, launch).real
        launch /= np.sqrt(weight)
        start, end = [np.sum(abs(y[n + 1 :]) ** 2) for y in (launch, u @ launch)]
        prediction = np.vdot(x, current @ x).real
        assert abs(prediction - weight * (end - start)) < 1e-12
        return dict(weight=weight, before=start, after=end, current=prediction)

    modes = flowing if n == 4 else v[:, [i, j]]
    records = [shoot(x) for x in modes.T]
    records.sort(key=lambda r: r["before"] if n != 4 else r["current"])
    return dict(
        period=n,
        gap=gap,
        modes=records,
        positive_flow=shoot(flowing[:, 1]),
        compressed_speeds=speeds.tolist(),
    )


def report():
    data = json.loads(g.INPUT.read_text())
    assert data["manifest"] == g.PIN and data["packet_sha256"] == g.SOURCE
    profiles = {}
    checks = 0
    for src in data["sources"]:
        for row in src["settings"]:
            sector, ix = g.guide(src, row)
            result = trial(g.step(sector, ix), period(sector, ix))
            key = f"{row['pattern']}_{row['f']}"
            prior = profiles.setdefault(key, result)
            assert abs(prior["gap"] - result["gap"]) < 1e-12
            for reading, ref in zip(prior["modes"], result["modes"], strict=True):
                assert abs(reading["current"] - ref["current"]) < 1e-12
            checks += 1
    return dict(manifest=g.PIN, packet=g.SOURCE, checked=checks, profiles=profiles)


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
