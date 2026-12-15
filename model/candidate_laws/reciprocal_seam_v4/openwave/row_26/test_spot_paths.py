"""Independent mark propagation with explicit even and odd GH preparations.

Cuts t and t+1 surround layer t mod 5. In this single-tag sector electric
energy is a constant plus a one-site potential. Until DG at 8 the left
branch cannot know the GH parity: DG at 3 sees only G's uniform marginal.
The first GH and GI can split a tag only into previously tag-free outputs,
so even G,H,I occupancy stays independent. A slope originating on DG8
can reach BC only at 15, BF at 16, AB at 17. This applies to arbitrary
coherences on ABCDF prepared independently of the GH lottery.
"""

from itertools import combinations_with_replacement, permutations

import numpy as np
import pytest
from scipy.sparse import csr_matrix, diags, eye
from scipy.sparse.linalg import expm_multiply

from . import spot_metric as m
from ..row_27 import live_range


LABELS = "ABCDEFGHI"
LAYERS = (("BC", "GI"), ("CD", "BF"), ("DE", "AB"), ("DG",), ("GH",))


def potential(k, j):
    baseline = live_range.launch(k, j)
    routes = ("DC CB BA", "DC CB", "DC", "", "DE", "DC CB BF", "DG", "DG GH", "DG GI")
    prices = []
    for path in routes:
        flux = baseline.copy()
        for edge in path.split():
            flux[edge] += k
        prices.append(sum(v * v for v in flux.values()) / 108)
    return np.array(prices) - prices[3]


def propagate(tag, prices):
    # Fixed inventory bases, no use of the candidate's layer factorization.
    prob = np.zeros((2, 19, 9, 5, 5), complex)
    for g, h in combinations_with_replacement((1, 2, 3), 2):

        def word(mark, left, right):
            v = [3] * 9
            v[mark], v[left], v[right] = tag, g, h
            return tuple(v)

        basis = sorted({word(*p) for p in permutations(range(9), 3)})
        index = {w: i for i, w in enumerate(basis)}
        where = np.array([v.index(tag) for v in basis])
        dim = len(basis)
        layers = []
        for layer in LAYERS:
            H = diags(prices[where])
            for pair in layer:
                x, y = map(LABELS.index, pair)
                perm = np.arange(9)
                perm[x], perm[y] = y, x
                swap = [index[tuple(v)] for v in np.array(basis)[:, perm]]
                S = csr_matrix((np.ones(dim), (np.arange(dim), swap)), shape=(dim, dim))
                H = H + np.pi / 4 * (eye(dim) - S)
            layers.append(-1j * H)
        # Five columns per parity. Six symmetric inputs, three alternating.
        u = np.zeros((dim, 5 if g == h else 10), complex)
        for i, p in enumerate((0, 1, 2, 3, 5)):
            a, b = index[word(p, 6, 7)], index[word(p, 7, 6)]
            if a == b:
                u[a, i] = 1
            else:
                u[a, i], u[b, i] = np.array([1, 1]) / np.sqrt(2)
                u[a, i + 5], u[b, i + 5] = np.array([1, -1]) / np.sqrt(2)
        for t in range(1, 19):
            for i in range(9):
                z = u[where == i]
                for side in range(z.shape[1] // 5):
                    block = z[:, 5 * side : 5 * side + 5]
                    prob[side, t, i] += block.conj().T @ block / (6 if side == 0 else 3)
            if t < 18:
                u = expm_multiply(layers[t % 5], u)
    return prob


@pytest.mark.parametrize(
    ("tag", "k", "j"), [(4, 1, 0), (4, 1, 6), (5, 4, 0), (5, 4, 3)]
)
def test_paths_and_locality(tag, k, j):
    base = live_range.launch(k, j)
    example = m.chart(1, 2, tag, j)
    assert tuple(tuple(m.PAIRS[i] for i in t) for t in example.layers) == LAYERS
    assert example.fluxes[0] == tuple(
        base[e] if e in base else -base[e[::-1]] for e in m.PAIRS
    )
    even, odd = propagate(tag, potential(k, j))
    changes = np.max(abs(odd - even), axis=(2, 3))
    assert np.max(changes[1:17, [0, 5]]) < 2e-14
    assert list(np.argmax(changes > 1e-12, axis=0)) == [
        18,
        16,
        12,
        9,
        13,
        17,
        9,
        10,
        11,
    ]

    # s is the separately calibrated unmarked relay score, p the initial odd rate.
    forms = m.panels(tag, j, [13])[13]
    for p, shift in ((1 / 6, 0.0), (1 / 3, 0.02), (1 / 2, -0.01)):
        x = m.CENTRE + np.array([shift, 0, -shift])
        psi = m.feature(x) @ m.settings()
        psi /= np.linalg.norm(psi)
        expected = (psi.conj() @ ((1 - p) * even[13] + p * odd[13]) @ psi).real
        s = (p + 1 / 3) / 2
        actual = m.metric(forms[0] + (s - 1 / 3) * forms[1], x)[0]
        np.testing.assert_allclose(actual, expected, rtol=0, atol=3e-13)
