"""Ground one owner and solve a second time from the settled labels."""

from cmath import phase
import json
from math import prod

import numpy as np
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure import measure as m

R = json.loads(m.OUT.read_text())["records"]
SOURCE = json.loads(m.support.OUT.read_text())["source"]


def test_replay():
    assert json.loads(json.dumps(m.run()))["records"] == R


def test_prices_from_final_words():
    for name, row in R.items():
        _, edges, sites, d, _, inside, _ = m.aperture(SOURCE, name != "three")
        word = {int(k): v for k, v in row["labels"].items()}
        grounded = d[1:, :]
        lift = grounded.T * (grounded * grounded.T).inv()

        def stationary():
            return lift * sp.Matrix([m.native.Q[word[x]] for x in sites[1:]])

        initial = stationary()
        final = initial.copy()
        for a, b in row["exchanges"]:
            word[a], word[b] = word[b], word[a]
            final[edges.index(tuple(sorted((a, b))))] += 1 if a < b else -1
        assert (stationary() == final) == row["stationary"]
        delta = (final.dot(final) - initial.dot(initial)) / 36
        assert str(delta) == row["work"]
        assert (
            sum(d[i, :].dot(initial) for i, x in enumerate(sites) if x in inside)
            == row["inside_charge"]
        )
        z = prod(complex(2 * t["X"] - 1, 2 * t["Y"] - 1) for t in row["readouts"])
        assert abs(z) > 0.98 and abs(3 * phase(z) + float(delta)) < 1e-11
    assert [R[n]["work"] for n in ("three", "lower", "double", "vacancy")] == [
        "-1/18",
        "1/9",
        "1/9",
        "5/18",
    ]


def test_pulse_and_response():
    _, edges, _, _, c, _, cut = m.aperture(SOURCE, True)
    rng = np.random.default_rng(208)
    g = np.array([int(t in cut) - int(t[::-1] in cut) for t in edges])
    assert np.count_nonzero(g) == 8
    c = np.array(c, dtype=float)
    e, b = rng.normal(size=len(edges)), rng.normal(size=c.shape[1])

    def price(e, b):
        return (e @ e + b @ b - e @ c @ b / 3) / 36

    assert np.array_equal(c.T @ g, np.zeros(c.shape[1]))
    delta = price(e + g, b) - price(e, b)
    h = e + g
    w = b.copy()
    for _ in range(16):
        b -= c.T @ e / 3
        e += c @ b / 3
        w -= c.T @ h / 3
        h += c @ w / 3
        assert np.max(abs(w - b)) < 1e-12 and np.max(abs(h - e - g)) < 1e-12
        assert abs(price(h, w) - price(e, b) - delta) < 1e-12
    assert [645, 690, "1/9"] in R["opened"]["after_one"]["exterior_changes"]
    assert [645, 690, "-1/9"] in R["lower"]["omit_H"]["exterior_changes"]
    assert not R["lower"]["after_one"]["exterior_changes"]
