"""Fixed charge, single polarizers and their coincidences on the same seven holders."""

from itertools import combinations, product

import numpy as np

from ...cell import port_service
from ...dynamics import Sector
from . import guide_balance as guide
from . import guide_entropy as entropy
from .seven_registration import KEYS


def close(x, y):
    np.testing.assert_allclose(x, y, atol=4e-13, rtol=0)


def release(neutral=False):
    contacts = []
    exits = []
    for row in guide.a.DATA["records"]:
        i = KEYS.index(row["offset"])
        for e, slot in enumerate(row["slots"]):
            if not (row["offers"] >> e & slot["other_offers"] >> slot["reply"] & 1):
                continue
            j = slot["neighbour"]
            if j in KEYS:
                if i < KEYS.index(j):
                    contacts.append((slot["rank"], (i, KEYS.index(j))))
            else:
                exits.append((i, slot["rank"]))
    assert sorted(exits) == [(6, 9), (6, 11)]
    ranks, edges = zip(*sorted(contacts), strict=True)
    assert ranks == (4, 5, 6, 10, 15, 26)
    assert edges == ((1, 2), (2, 3), (3, 4), (3, 6), (1, 5), (0, 1))
    # Relabel to ABCDEFG. Every bridge cuts off a component not containing G.
    labels = dict.fromkeys(range(7), 1)
    labels[1] = 4 if neutral else 2
    f = (2, 3, -1, 5, -1, 1) if neutral else (3, 4, -1, 6, -1, 1)
    s = Sector(edges, labels, f)
    assert s.exterior == (0,) * 6 + (6 if neutral else 7,)
    return s


def test_all_bridge_records_and_charge_control():
    s = release()
    assert s.fluxes == ((3, 4, -1, 6, -1, 1),) * 7
    close(s.electric, 64 / 108)
    # Different balanced supply. A neutral upper at B or C is visible at BC.
    z = release(neutral=True)
    records = {w.index(4): f for w, f in zip(z.words, z.fluxes, strict=True)}
    assert records[1] == (2, 3, -1, 5, -1, 1)
    assert records[2] == (3, 3, -1, 5, -1, 1)


def states():
    s = release()
    order = np.argsort([w.index(2) for w in s.words])

    def u(t):
        columns = [s.evolve(t, v) for v in np.eye(7)]
        return np.column_stack(columns)[np.ix_(order, order)]

    # Full electric propagation of the two contrasts, aligned at five.
    marks = guide.directions() / 7
    ref = (np.eye(7) + np.ones((7, 7))) / 14
    assert np.linalg.eigvalsh(ref + marks / 32).min() > 0
    assert np.linalg.eigvalsh(ref - marks / 32).min() > 0
    for t in range(5, 9):
        a = u(t) @ u(5).conj().T
        close(a @ ref @ a.conj().T, ref)
        yield t, a @ marks @ a.conj().T


def test_single_and_pair_pilots():
    p = np.asarray(port_service())[:, :3, :3]
    close(p @ p.conj(), 0)
    j = p - p.conj()
    z = j[:, 0, 1].imag
    close(z @ z, 4)
    gram = (np.einsum("aij,bji->ab", j, j) / 2).real
    assert np.linalg.matrix_rank(gram, tol=1e-10) == 3
    close(gram.diagonal(), 1)
    close(z[[0, 1]] ** 2, [(1 + 1 / np.sqrt(5)) / 2, 0])

    # Project products directly from the three occupied colours. Each site
    # has all three outcomes, including the zero sign.
    settings = (-1, 0, 1)
    answers = np.array(list(product(settings, repeat=3)))
    scores = sum(answers[:, i] * answers[:, k] for i, k in combinations(range(3), 2))
    tests = np.stack([p.conj(), np.eye(3) - p - p.conj(), p], axis=1)
    indices = [0, 9, 3, 1]  # no mark inside, then mark at B, C, D
    effects = []
    for port in tests:
        rows = []
        for i, k, m in answers + 1:
            full = np.kron(np.kron(port[i], port[k]), port[m])
            rows.append(full[np.ix_(indices, indices)])
        effects.append(rows)
    effects = np.asarray(effects)
    close(effects.sum(axis=1), np.tile(np.eye(4), (12, 1, 1)))

    # Check the indicator identity as an effect on the whole local support.
    mean_score = np.einsum("a,aij->ij", scores, effects.mean(axis=0))
    same_sign = np.zeros((4, 4))
    same_sign[0, 0] = 1 / 4
    same_sign[1:, 1:] = 1 / 4
    close((np.eye(4) + 3 * mean_score) / 4, same_sign)

    for t, changes in states():
        close(np.diagonal(changes, axis1=-2, axis2=-1), 0)
        local = np.zeros((2, 4, 4), complex)
        local[:, 1:, 1:] = changes[:, 1:4, 1:4]
        local[:, 0, 0] = -np.trace(local, axis1=1, axis2=2)
        rates = np.einsum("sij,paji->spa", local, effects).real
        for site in answers.T:
            for outcome in settings:
                close(rates[:, :, site == outcome].sum(axis=-1), 0)
        avg = rates @ scores
        response = -4 * np.array([1, t in (6, 7)]) / 7
        close(avg, np.outer(response, z**2))
        close(avg.mean(axis=1), response / 3)
        close(-3 * np.log(5 / 3) / 4 * avg.mean(axis=1), entropy.slopes(t, 0.5)[2])
