"""Independent incidence, phase and charge-word checks."""

from fractions import Fraction as F
from itertools import product
import json

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_23.charge_origin import study


def test_readings():
    assert study.run() == json.loads(study.FILE.read_text())


def test_relative_work():
    t, _, _, d, _, _ = study.acquire.chart(1)
    D = d.toarray()
    cal = json.loads(study.FILE.read_text())["calibration"]
    # Build every gradient from its charges, without using the star formula.
    adjacent = [set(np.flatnonzero((D @ D.T)[i] < 0)) for i in range(80)]
    G = np.linalg.pinv(D)

    def E(h):
        q = np.zeros(80)
        q[h] = -3
        q[list(adjacent[h])] = 1
        return G @ q

    weights = 1 + (1 + np.arange(105)) / 105

    def work(x):
        return (x * x) @ weights / 18

    seen = set()
    for row in cal["covered"]:
        h = row["center"]
        seen.add(h)
        starts = []
        for (a, k), p in zip(
            row["tip_and_reference"], row["unequal_spoke_bills"], strict=True
        ):
            x = E(k)
            shift = np.zeros(105)
            shift[t.seams.index(tuple(sorted([h, a])))] = 1 if a < h else -1
            assert abs(work(x + shift) - work(x) - float(F(p))) < 1e-12
            starts.append(shift)
        assert np.linalg.norm(sum(starts) - E(h)) < 1e-12
        assert abs(float(F(row["unequal_total"])) - work(E(h))) < 1e-12
    hubs = {i for i, a in enumerate(adjacent) if len(a) == 3}
    assert hubs - seen == set(cal["uncovered"])
    for h in hubs - seen:
        assert any(
            all(
                abs(E(k)[t.seams.index(tuple(sorted([a, h])))]) > 0.5
                or a in adjacent[k]
                or k == a
                for k in adjacent[h] & hubs
            )
            for a in adjacent[h]
        )


def test_words():
    # Every single-site change, including changing a negative to a colour,
    # at up to four sites. Unchanged positions elsewhere may balance either end.
    charges = (-3, 0, 1)
    for count in range(1, 5):
        hits = set()
        for q in product(charges, repeat=count):
            for r in product(charges, repeat=count):
                delta = r.count(1) - q.count(1)
                if not delta or sum(q) != sum(r):
                    continue
                assert all(a != b for a, b in zip(q, r))
                assert sum(x * x for x in r) - sum(x * x for x in q) == 4 * delta
                assert sum((x - y) % 3 != 0 for x, y in zip(q, r)) >= 3
                hits.add(delta)
        assert hits == ({-3, 3} if count == 4 else set())


def test_echo():
    # Solve the bridge with each lower placement and compare a two-arm echo.
    _, _, _, d, _, _ = study.acquire.chart(1)

    def energy(neg):
        q = np.zeros(80)
        q[neg] = -3
        q[[1, 10, 25]] = 1
        E = np.linalg.lstsq(d.toarray(), q, rcond=None)[0]
        return E @ E / 18

    def read(A, B, n):
        x = np.exp(-1j * n * np.array([A, B]) / 6)
        return abs(np.array([[1, 1], [1, 1j]]) @ x / 2) ** 2

    for row in json.loads(study.FILE.read_text())["comparisons"]:
        n = row["records"]
        for b in (0, 0.25, -0.1):
            p = read(energy(12) + b * 2 / 3, energy(16) + b * 2 / 3, n)
            np.testing.assert_allclose(p, row["bridge"], rtol=0, atol=1e-12)
        for b, rest, name in [
            (0, 0, "native"),
            (0.25, 0, "contact"),
            (0, 1 / 18, "contact"),
            (0.25, -1 / 18, "native"),
        ]:
            p = read(0, (3 + 12 * b) / 18 + rest * 3, n)
            np.testing.assert_allclose(p, row["supplied_" + name], rtol=0, atol=1e-12)
