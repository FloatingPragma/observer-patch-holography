"""First price after the selected recapture and limits of the colour comparison."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np
import sympy as sp

from . import retention_sign as r
from ...research.repair_geometry import colour

DATA = json.loads(Path(r.__file__).with_suffix(".json").read_bytes())
CONTROL = DATA["control"]
UNIT = 10**12


def test_price_on_the_selected_route():
    assert DATA["layers"] == [[8, 4, 0], [9, 3, 7, 1], [6, 10, 2], [5]]
    for word, end, price in zip(
        CONTROL["initial"], CONTROL["middle"], (29, 47), strict=True
    ):
        # No other visit changes the multiset in the prefix ending at j.
        transfers, turns = [], []
        for layer in DATA["layers"]:
            for j in layer:
                if sorted(word[: j + 1]) != sorted(end[: j + 1]):
                    transfers.append(j)
                    word = word[:j] + word[j : j + 2][::-1] + word[j + 2 :]
                elif word[j : j + 2] == "11":
                    turns.append(word[: j + 1].count("1"))
        assert word == end and transfers == [4, 3, 2] and turns == [5, 3]
        assert end[:2] == "05" and end[4:6] == end[8:10] == "11"
        assert end[:4].count("1") == 1 and end[:8].count("1") == 4
        cuts = np.cumsum([r.e.m.Q[int(x)] for x in end])
        assert cuts @ cuts == price

    names, columns = colour.products()
    d = columns[:, 0]  # Six times the product of the alternating triples.
    swap = [colour.action(names, i, i + 1) for i in range(5)]
    # Two times T34 d as two integer columns.
    u = np.column_stack([d + d[swap[2]], d[swap[2]] - d])
    assert (u * u).sum() == 144
    for j, mean in [(1, -48), (4, -144)]:
        assert (u * u[swap[j]]).sum() == mean
        assert d @ d[swap[j]] == -36
    # All three terminal odd signs on a single resolved word erase colour history.
    reduced = columns
    for j in (0, 2, 4):
        reduced = reduced - reduced[swap[j]]
    assert sp.Matrix(columns).rank() == 5
    assert sp.Matrix(reduced).rank() == 1


def bank(form):
    """Twice the complex form in trillionths from binary probabilities."""
    n = len(form)
    basis = np.eye(n)

    def frequency(z):
        p = (z.conj() @ form @ z).real
        assert 0 <= p <= 1
        return int(round(UNIT * p))

    diagonal = [frequency(v) for v in basis]
    h = sp.diag(*[2 * p for p in diagonal])
    for i, j in combinations(range(n), 2):
        a, b = (
            2 * frequency((basis[i] + z * basis[j]) / np.sqrt(2))
            - diagonal[i]
            - diagonal[j]
            for z in (1, 1j)
        )
        h[i, j] = a - sp.I * b
        h[j, i] = a + sp.I * b
    return h


def positive(h):
    for j in range(1, h.rows + 1):
        assert h[:j, :j].det(method="domain-ge") > 0


def test_conditional_colour_after_ten_free_sweeps():
    assert DATA["manifest"] == r.e.m.source(False)[0]["manifest_sha256"]
    assert all(DATA[k] == v for k, v in r.e.m.route(12, False).items())
    _, words, v, _, _, d, _ = next(r.e.stops(False, "release", (40,)))
    swaps, _ = r.e.projection()
    recapture = (d + 1j * (swaps[2] @ d)) / (1 + 1j)
    reject = np.eye(5) - np.outer(recapture, recapture.conj())
    for j, (end, percent) in enumerate(zip(CONTROL["middle"], (10, 28), strict=True)):
        row = np.flatnonzero((words == list(map(int, end))).all(1)).item()
        x = v[row]
        # Read the selected colour on a uniform mixture of all six launches.
        positive(bank(x @ x.conj().T / 6) - 2 * 9000 * sp.eye(5))
        # With matched initial class, read rejection and layout on fresh trials.
        y = x[:, 3 * j : 3 * (j + 1)]
        a = bank(y.conj().T @ y)
        b = bank(y.conj().T @ reject @ y)
        positive(100 * b - percent * a - 2 * 100 * 6000 * sp.eye(3))
        # Choose link 4 or 8 uniformly and require its odd sign with the layout.
        odd = (2 * np.eye(5) - swaps[1] - swaps[4]) / 4
        difference = 6 * bank(y.conj().T @ odd @ y) - 5 * a
        z = sp.Matrix([1, -sp.I, 0] if j == 0 else [1, 0, 1 - sp.I])
        assert difference[0, 0] < -2 * 100000
        assert (z.H * difference * z)[0].expand() > 2 * 100000 * z.dot(z.conjugate())
