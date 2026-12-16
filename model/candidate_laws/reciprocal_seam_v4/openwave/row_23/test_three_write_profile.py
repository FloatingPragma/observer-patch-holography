"""Direct probabilities for complete terminal records and an independent cost check."""

from itertools import combinations, product
import json

import numpy as np
from scipy.linalg import expm

from . import three_write_profile as p
from ..row_26 import layer_current as lc
from ..row_26 import probe_guide as g

n = p.n


def test_cost_and_ranks():
    data = p.report()
    assert data == json.loads(p.OUT.read_text())
    assert data["error_factors"] == dict(q=[2, 3, 7, 7, 3, 2], Q=16, J34=10)
    assert data["ranks_with_one_and_with_profile"] == [
        [6, 10],
        [9, 11],
        [11, 13],
        [14, 14],
    ]
    assert data["products_then_singles"] == [23, 36]
    # Index every selectable appointment by its first identical effect.
    u = n.ID
    blocks, _ = p.classes()
    eligible = {key: [] for key in p.PANEL}
    for t, step in enumerate((n.B, n.A, n.B, n.A)):
        for i, h in enumerate(n.P, 1):
            x = u.conj().T @ h @ u
            [key] = [k for k, v in blocks.items() if np.array_equal(v, x)]
            if key in eligible:
                eligible[key].append((t, i))
        u = step @ u

    def cost(assignment):
        return sum(
            max(
                int((t, i) in assignment) + int((t, i + 1) in assignment)
                for i in range(1, 6)
            )
            for t in range(4)
        )

    assert min(map(cost, product(*eligible.values()))) == cost(p.PANEL) == 5


def test_joint_sign_timing():
    # Reconstruct complete sign probabilities by direct branch measurements.
    delta = lc.prepare(1) - lc.prepare(-1)
    for t, gate in enumerate((n.B, n.A, n.B)):
        for k in (1, 2, 3):
            for subset in combinations(range(5), k):
                if any(i + 1 in subset for i in subset):
                    continue
                for answers in product((0, 1), repeat=k):
                    branch = delta
                    for i, odd in zip(subset, answers, strict=True):
                        x = n.P[i] if odd else n.ID - n.P[i]
                        branch = x @ branch @ x
                    assert branch.trace() == 0
        delta = gate @ delta @ gate.conj().T
    assert np.trace(n.P[0] @ delta) == -0.25


def test_terminal_probabilities_on_registered_guides():
    for sheet in g.registration().values():
        s, _, launch, _ = g.open_guide(sheet, (), (), field=0)
        ix = [s.edges.index(tuple(sheet[0][j : j + 2])) for j in range(5)]
        # Embed all twenty launch columns at once. Record odd sign amplitudes.
        u = launch
        observed = {}
        for t in range(4):
            for stop, i in p.PANEL:
                if stop == t:
                    odd = (u - u[s.swaps[ix[i - 1]]]) / 2
                    observed[t, i] = odd.conj().T @ odd
            u = expm(-1j * s._generator(s.layers[t % 2])) @ u
        direct = []
        for i in range(6):
            a, b = (i, i - 1) if i % 2 else (i - 1, i)
            if i in (0, 5):
                turn = launch
                first = 0
            else:
                turn = expm(-1j * s._generator([ix[a]])) @ launch
                x = (launch - launch[s.swaps[ix[a]]]) / 2
                first = x.T @ x
            y = (turn - turn[s.swaps[ix[b]]]) / 2
            direct.append(first + 2 * y.conj().T @ y)
        np.testing.assert_allclose(p.infer(observed), direct, atol=1e-13, rtol=0)
