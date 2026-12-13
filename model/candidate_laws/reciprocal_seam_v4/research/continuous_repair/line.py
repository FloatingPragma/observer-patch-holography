"""Predict the response to a weak incoming phase using the measured local line."""

from math import sqrt, acos, cos
from pathlib import Path
import json
import numpy as np
from scipy.linalg import expm

from ...runner import check
from .law import G, Record, build

OUT = Path(__file__).with_name("line.json")


def cell(r):
    words, k, d, h = build(Record((6, 0), (r,), (0,)), ((0, 1),))
    order = [
        next(i for i, w in enumerate(words) if w.tags == key)
        for key in ((6, 0), (4, 5), (5, 4))
    ]
    assert all(w.field == (r + 3 * int(w.tags[0] == 4),) for w in words)
    return h.toarray()[np.ix_(order, order)]


def charge(H, n):
    return float(abs(expm(-1j * n * H)[1, 0]) ** 2)


def trial(r):
    H = cell(r)
    first, second = [charge(H, t) for t in [1, 2]]
    c = second / (2 * first) - 1
    omega = acos(c)
    factor = first / (1 - c)
    predicted = [factor * (1 - cos(n * omega)) for n in (3, 6, 18)]
    measured = [charge(H, n) for n in (3, 6, 18)]
    np.testing.assert_allclose(measured, predicted, atol=2e-13, rtol=0)
    alpha = (6 * r + 9) / 108
    assert abs(omega - sqrt(4 * G**2 - 2 * G * alpha + alpha**2)) < 1e-13
    # Prepare the minimum mode and apply a phase to just the shifted reading.
    # At 0 the lower mode of the bright pair is above the silent mode.
    eigen, u = np.linalg.eigh(H)
    z = u[:, 0]
    blade = np.diag([1, 1j, 1])
    low, high = map(float, (eigen[1] - eigen[0], eigen[2] - eigen[0]))
    samples = []
    for n in (0, 1, 2, 3, 6, 18):
        p = float(abs((expm(-1j * n * H) @ blade @ z)[1]) ** 2)
        # Three local eigenvectors, only two with charge contrast.
        a = 0.0 if r == 0 else float(z[1] ** 2)
        ideal = a * abs(1 + (1j - 1) * (a + (1 - a) * np.exp(-1j * n * omega))) ** 2
        assert abs(p - ideal) < 1e-12
        samples.append(round(p, 12))
    return dict(
        circulation=r,
        first=first,
        second=second,
        bright_gap=omega,
        ground_gaps=[low, high],
        held=measured,
        predicted=predicted,
        phase_control=samples,
    )


def run():
    return dict(trials=[trial(r) for r in (0, -3)])


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    r = run()
    if p.parse_args().write:
        OUT.write_text(json.dumps(r, indent=2) + "\n")
    check(r, json.loads(OUT.read_text()))
    print(r)
