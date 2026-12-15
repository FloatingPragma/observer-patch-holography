"""Raw Sector replay, the 14-write interference control and sweep covariance."""

import json

import numpy as np
from scipy.linalg import expm
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply

from ...dynamics import Sector
from . import charged_span as m


def test_full_native_replay():
    receipt = m.read()
    assert receipt == json.loads(m.OUT.read_text())
    holders, times, _ = m.w.chart()
    path = holders[m.LEFT : m.RIGHT + 1]
    lab = dict.fromkeys(path, 0)
    lab.update(zip(path[5:8], (1, 2, 5), strict=True))
    block = Sector(
        list(zip(path[:-1], path[1:], strict=True)), lab, [-3] * 5 + [-2, -1] + [-4] * 3
    )
    word = [tuple(w[block.owners.index(h)] for h in path) for w in block.words]
    active = [np.flatnonzero(times[m.LEFT : m.RIGHT] == j) for j in range(7)]
    op = [csr_matrix(-1j * block._generator(edges)) for edges in active]

    def ket(places):
        v = np.zeros(len(word), complex)
        v[word.index(m.launch(places, (5, 1, 2)))] = 1
        return v

    # At B2 take the inverse of the A8 turn on the lower and its previous
    # five waits. The other two charges see the same evolution in both terms.
    d = np.diag([0, -27 / 108])
    h = d + np.pi / 4 * np.array([[1, -1], [-1, 1]])
    a, b = expm(5j * d) @ expm(1j * h)[:, 1]
    basis = np.column_stack([ket((i, 222, 223)) for i in (220, 221)])
    selected = basis @ np.array([a, b])
    control = basis @ np.array([-a, b])
    pair = expm_multiply(
        -op[0], expm_multiply(-op[1], np.column_stack((selected, control)))
    )
    cols = [word.index(u) for u in m.inputs()]
    assert len(cols) == 60
    assert np.linalg.norm(pair[cols], axis=0).min() > 1 - 1e-13
    initial = np.eye(len(word), dtype=complex)[:, cols]
    # Direct measurements without any intervening projection.
    v = np.column_stack((initial, pair))
    opened = np.array([m.hit(u) for u in word])
    for n in range(15):
        v = expm_multiply(op[n % 7], v)
        if n < 14:
            assert np.linalg.norm(v[opened, -2]) < 1e-12
        if n == 13:
            assert np.linalg.norm(v[opened, -1]) ** 2 > 0.01
    data = v[opened, :-2]
    p = np.linalg.norm(v[opened, -2]) ** 2
    assert abs(p - receipt["control_compact_through_14"] / m.SCALE) < 1 / m.SCALE
    eig = np.linalg.eigvalsh(data.conj().T @ data)
    np.testing.assert_allclose(eig[0], 0.05248824052, rtol=0, atol=1e-10)
    for name, order in zip(
        ("CCL", "CLC", "LCC"), ((1, 2, 5), (1, 5, 2), (5, 1, 2)), strict=True
    ):
        col = m.inputs().index(m.launch((220, 221, 222), order))
        p = np.linalg.norm(data[:, col]) ** 2
        assert (
            abs(p - receipt["touching_distinct_colours"][name] / m.SCALE) < 1 / m.SCALE
        )


def test_wait_gauge_and_cell_translation():
    # All positions on the six-place irregular patch, including crossed charge orders.
    _, t, _ = m.w.chart()
    times = t[219:224]
    sector = Sector(
        [(i, i + 1) for i in range(5)],
        dict(enumerate([1, 2, 5, 0, 0, 0])),
        [-2, -1, -4, -4, -4],
    )
    steps = [sector._generator(np.flatnonzero(times == n)) for n in range(7)]
    prices = np.array(sector.fluxes) ** 2 / 108
    diagonal = np.diag(sector.electric)
    advance = np.eye(len(prices), dtype=complex)
    folded = advance.copy()
    for n, step in enumerate(steps):
        advance = expm(-1j * step) @ advance
        count = prices[:, times == n].sum(axis=1)
        turn = expm(-1j * (step - diagonal + np.diag(count)))
        folded = turn @ (np.exp(-6j * count)[:, None] * folded)
    # Before A exactly 6-t idle writes have accumulated since the prior turn.
    gain = np.exp(1j * (prices @ (6 - times)))
    np.testing.assert_allclose(
        gain[:, None] * advance, folded * gain, rtol=0, atol=3e-14
    )

    # Two alternating layers with a two-site shift and no edge encounters.
    def output(shift):
        labels = [0] * 10
        labels[2 + shift : 5 + shift] = [5, 1, 2]
        fields = -3 + np.cumsum([{5: -3, 1: 1, 2: 1, 0: 0}[i] for i in labels])[:-1]
        chain = Sector(
            [(i, i + 1) for i in range(9)], dict(enumerate(labels)), fields.tolist()
        )
        a = chain.launch()
        for j in range(2):
            edges = np.arange(j, 9, 2)
            cost = (np.array(chain.fluxes)[:, edges] ** 2).sum(axis=1) / 108
            h = chain._generator(edges) + np.diag(cost - chain.electric)
            a = expm_multiply(csr_matrix(-1j * h), np.exp(-6j * cost) * a)
        return {
            word[shift : shift + 8]: amp
            for word, amp in zip(chain.words, a, strict=True)
            if abs(amp) > 1e-12
        }

    base, shifted = output(0), output(2)
    assert base.keys() == shifted.keys()
    for word, amp in base.items():
        assert abs(shifted[word] - np.exp(1j * 98 / 108) * amp) < 1e-13


def test_nine_stock_translation_and_bounded_continuation():
    _, times, _ = m.w.chart()
    # Mobile 0…455, with two additional vacancies on each side at least.
    assert len(times) == 455 and np.all((0 <= times) & (times < 7))
    head, tail = (1 if x == 0 else 0 for x in (times[0], times[-1]))
    extended = np.r_[[head, 1 - head, head], times, [tail, 1 - tail, tail]]
    depth, _ = m.w.warp(extended, 0)
    assert depth[2] == depth[0] and depth[-3] == depth[-1]
    for counts, entering, change in (((6, 1, 2), 0, 0), ((6, 2, 1), -3, 126)):
        charge = np.repeat([1, 0, -3], counts)
        assert entering + charge.sum() == 0 and len(charge) == 9
        for names in (charge, charge[::-1], charge[[6, 2, 7, 0, 1, 8, 4, 3, 5]]):

            def price(shift):
                live = np.zeros(16, dtype=int)
                live[1 + shift : 10 + shift] = names
                return 7 * np.sum((entering + live.cumsum()[:-1]) ** 2)

            assert price(2) - price(0) == change
