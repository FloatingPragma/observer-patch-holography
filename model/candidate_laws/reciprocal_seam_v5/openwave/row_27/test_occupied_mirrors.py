"""Direct gate checks against the positive-tag factorization and all-return tail."""

import json
from collections import Counter
from fractions import Fraction as F
from math import exp

import numpy as np
from scipy.linalg import expm

from . import occupied_mirrors as m


def law(n):
    def one(k):
        near = F(1, 4) ** k
        return {1: near, 3: F(3, 4) ** (k - 1) / 4 - near}

    scale = m.ALPHA / 4
    if n == 1:
        return Counter({0: scale})
    probs = Counter()
    for key, p in one(n - 1).items():
        probs[key] = probs[4 * key] = scale * p
    for k in range(1, n - 1):
        for left, p in one(k).items():
            for right, q in one(n - 1 - k).items():
                probs[left + 4 * right] += scale * p * q
    return probs


def test_gate_law_and_tail():
    panel = m.b.sector(m.b.panel()[0])
    homes = [panel.owners[w.index(4)] for w in panel.words]
    for layer in panel.layers:
        u = expm(-1j * panel._generator(layer))
        ref = np.eye(len(homes), dtype=complex)
        for i in layer:
            x, y = map(homes.index, m.b.TREE[i])
            ref[x, x] = ref[y, y] = (1 - 1j) / 2
            ref[x, y] = ref[y, x] = (1 + 1j) / 2
        assert np.max(abs(u - ref)) < 1e-14
        if 1 in layer:
            psi = np.zeros(len(homes), complex)
            psi[homes.index(729)], psi[homes.index(731)] = 2, 1j
            assert (
                abs(abs((u @ psi)[homes.index(731)]) ** 2 / 5 - float(m.ALPHA)) < 1e-14
            )
    records, late = m.stopped(panel.layers)
    assert records[:3] == [
        {0: F(9, 40)},
        {1: F(9, 160), 4: F(9, 160)},
        {1: F(9, 640), 4: F(9, 640), 5: F(9, 640), 3: F(9, 320), 12: F(9, 320)},
    ]
    away = m.ALPHA
    for n, observed in enumerate(records, 1):
        assert observed == law(n)
        away -= sum(observed.values())
        assert away == m.ALPHA * (n + 8) * F(3, 4) ** (n - 1) / 12
    assert late == away


def test_sampled_history():
    data = json.loads(m.OUT.read_bytes())
    assert m.report() == data
    exact = [law(n) for n in range(1, m.END + 1)]
    totals = sum(exact, Counter())
    n = data["attempts"]
    pairs = [
        (data["refused"], 1 - m.ALPHA),
        (data["still_away"], m.ALPHA - sum(totals.values())),
    ]
    for obs, model in zip(
        [*data["first_three_visits"], data["all_replies_by_deadline"]],
        [*exact[:3], totals],
        strict=True,
    ):
        assert set(obs) == {m.name(i) for i, p in model.items() if p}
        pairs.extend((obs[m.name(i)], p) for i, p in model.items() if p)
    assert len(pairs) == 19
    assert all(abs(F(count, n) - p) < F(7, 1000) for count, p in pairs)
    assert 2 * len(pairs) * exp(-2 * n * 0.007**2) < 1e-9


def test_two_appointments_with_only_source_questions():
    panel = m.b.sector(m.b.panel()[0])
    homes = [panel.owners[w.index(4)] for w in panel.words]
    u = [expm(-1j * panel._generator(layer)) for layer in panel.layers]
    travel = u[0] @ u[3] @ u[2]
    source = [homes.index(i) for i in (729, 731)]
    first = travel[:, source[1]].copy()
    assert abs(abs(first[source[1]]) ** 2 - 1 / 4) < 1e-14
    first[source] = 0  # Unnormalized miss. Preserve coherence between the arms.
    terms = travel[source[1], :] * (u[1] @ first)
    for i, home in enumerate(homes):
        assert abs(terms[i] - (1 / 4 if home in (728, 730) else 0)) < 1e-14
    assert abs(float(m.ALPHA) * abs(sum(terms)) ** 2 - 9 / 40) < 1e-14
    marked = sum(m.stopped(panel.layers, end=2)[0][1].values())
    assert marked == F(9, 80)
    assert abs(float(m.ALPHA) * sum(abs(terms) ** 2) - float(marked)) < 1e-14


def test_coherent_cascade():
    panel = m.b.sector(m.b.panel()[0])
    homes = [panel.owners[w.index(4)] for w in panel.words]
    u = [expm(-1j * panel._generator(layer)) for layer in panel.layers]
    steps = u[0] @ u[3] @ u[2]
    s = homes.index(731)
    psi = np.eye(len(homes), dtype=complex)[:, s]
    returned = []
    for _ in range(m.END):
        psi = steps @ psi
        returned.append(psi[s])
        psi[[s, homes.index(729)]] = 0
        psi = u[1] @ psi

    # Independently unroll a single arm's response to an impulse.
    r, t = (1 - 1j) / 2, (1 + 1j) / 2
    near = far = 0j
    arm = []
    for n in range(m.END):
        incoming = int(n == 0)
        arm.append(r * incoming + t * near)
        near = t * incoming + r * near
        near, far = r * near + t * far, t * near + r * far
    np.testing.assert_allclose(
        returned, np.convolve(arm, arm)[: m.END], rtol=0, atol=1e-13
    )


def test_seats_and_midpoints():
    ranks, views = m.b.panel()
    assert len(views) == 28
    backward = 0
    for v in views:
        m.b.bearings(v, ranks)
        source = v[729] + v[731]
        d = v[731] - v[729]
        a = -int(d[1])
        assert a in (1, 2) and np.array_equal(d, [-2, -a, -1])
        h, j = (2 * v[i] - source for i in (728, 776))
        assert np.array_equal(h, [-2, a, 1])
        assert np.array_equal(j, [-6, -a, -1])
        assert np.any(np.cross(h, j))
        backward += int(h @ d < 0)
    assert backward == 14
