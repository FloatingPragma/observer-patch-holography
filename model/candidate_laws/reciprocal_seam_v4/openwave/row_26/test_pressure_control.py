"""Integer check of a steady colour singlet perturbation on the Level 4 guide."""

from itertools import combinations, permutations

from flint import arb
import numpy as np

from . import survey_kernel


WORDS = np.array(sorted(set(permutations((0, 0, 1, 1, 2, 2)))), dtype=np.int64)
IDS = np.arange(len(WORDS))
SCALE = 144 * 32**2


def permute(*slots):
    order = np.arange(6)
    order[list(slots)] = slots[1:] + slots[:1]
    powers = 3 ** np.arange(5, -1, -1)
    return np.searchsorted(WORDS @ powers, WORDS[:, order] @ powers)


def determinants():
    def sign(slots):
        x, y, z = WORDS[:, slots].T
        return (y - x) * (z - x) * (z - y) // 2

    cols = [
        sign(t) * sign(sorted(set(range(6)) - set(t)))
        for t in combinations(range(6), 3)
    ]
    g = np.array(cols).T @ np.array(cols)
    assert g.trace() == 5 * 144 and np.array_equal(g @ g, 144 * g)
    for j in range(5):
        s = permute(j, j + 1)
        assert np.array_equal(g[s], g[:, s])
    return g


def play(x, order):
    # Real and imaginary integer parts. Each visit contributes a factor 2.
    a, b = x
    for j in order:
        s = permute(j, j + 1)
        a, b = a + b + (a - b)[s], b - a + (a + b)[s]
    return np.stack([a, b])


def adj(x):
    return np.stack((x[0].T, -x[1].T))


def times_i(x):
    return np.stack((-x[1], x[0]))


def test_steady_two_arms():
    assert survey_kernel.reference()[0][-1] > arb(".0025")
    assert 0.0025 / 729 > 64 * 5e-8
    b, a = (0, 2, 4), (1, 3)
    g = determinants()
    p = np.stack((g, np.zeros_like(g)))
    f = play(p, b + a)
    ff = play(f, b + a)
    x = (
        -6 * 32**2 * p
        - 8 * 32 * (f + adj(f))
        - 17 * 32 * times_i(f - adj(f))
        + 4 * times_i(ff - adj(ff))
    )
    assert np.array_equal(x, adj(x))
    after_b = adj(play(adj(play(x, b)), b))
    after_a = adj(play(adj(play(after_b, a)), a))
    assert np.array_equal(after_a, 32**2 * x)
    # Even the crude entrywise bound for 20 scaled turns and 6 traces fits.
    assert 20 * 64 * 4**20 * 6 * 90 < 2**63
    for y, scale in ((x, SCALE), (after_b, 64 * SCALE)):
        assert not y[:, IDS, IDS].sum(axis=1).any()
        for pair, shift in (((2, 3), 24), ((1, 2), -26), ((1, 3), 2)):
            i, j = pair
            assert y[0, IDS, permute(i, j)].sum() == -2 * shift * scale
            equal = WORDS[:, i] == WORDS[:, j]
            assert 2 * y[0, IDS, IDS][equal].sum() == -shift * scale
        for i, j, k in combinations(range(6), 3):
            pairs = [permute(i, j), permute(j, k), permute(i, k)]
            cycles = [permute(i, j, k), permute(i, k, j)]
            # Six times the symmetric projector kills the entire input space.
            perms = [IDS, *pairs, *cycles]
            assert not sum(g[u] for u in perms).any()
            if 0 < i and k < 5:
                # C,D and alternating weight have zero shift on every interior triple.
                assert not sum(y[:, IDS, u] for u in pairs).sum(axis=1).any()
                assert all(not y[:, IDS, u].sum(axis=1).any() for u in cycles)
            if (i, j, k) == (2, 3, 4):
                # Forgetting a measurement on 4 dephases its colour, with no reset.
                dephased = y[0] * (WORDS[:, 4, None] == WORDS[None, :, 4])
                assert sum(dephased[IDS, u].sum() for u in perms) == -60 * scale
