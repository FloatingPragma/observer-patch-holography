"""Free steps for all three slots and a signed mirror for each distinct leg."""

import json

import numpy as np
from scipy.sparse import csr_matrix

from . import turned_clock as s


def test_five_blanks():
    record = json.loads(s.OUT.read_text())
    assert json.loads(json.dumps(s.report())) == record
    assert record["weighted_closures"] == ["10/9", "10/9", "-8/9", "-3/2"]
    t = np.array([[[int(a), int(b)] for a, b in col] for col in record["fronts"]])

    def zero(first, second):
        i, j, k = first, second, first + second + 1

        def edge(a, b):
            return t[:, s.EDGES.index((a, b))] ** 2

        return (
            edge(0, i) + edge(0, j) - edge(0, k) - edge(i, j) + edge(i, k) + edge(j, k)
        )

    assert (zero(1, 2) + zero(1, 3)).tolist() == [
        [4, 4],
        [2, 2],
        [2, 2],
        [2, 2],
        [2, 2],
    ]
    square = record["range_squares"]
    assert square[0] == square[8] == 3 and square[1] == 1
    assert (t[:, 0] == 2).all() and (t[:, 1] == 1).all()
    changed = np.where(t[:, 8] != 2)
    assert np.array_equal(changed, [[2], [1]]) and t[2, 8, 1] == 1
    # An overfit control with three settings discarded, and plateaux.
    fake = np.array([0, 1, 1, 3])[t[1]] + np.array([0, 0, 2, 6])[t[3]]
    np.testing.assert_array_equal(fake.mean(1), square)


def test_active_measurements():
    marks, _ = s.registration()
    _, taps = s.measure(marks)
    ports, areas = s.h.field.chart()
    names, _, p = s.h.screen_patch.read()
    rows = {
        (int(n), k): r
        for n in names[p == 0]
        for k, r in enumerate(ports.get(n, []))
        if r
    }
    slots = {key: i for i, key in enumerate(rows)}
    i, j, v = zip(
        *[(slots[k], j, v) for k, r in rows.items() for j, v in r.items()], strict=True
    )
    area = np.array(areas)
    c = csr_matrix((v, (i, j)), shape=(len(rows), len(areas)), dtype=float)
    rim = c[:, area < 0].getnnz(axis=1) > 0
    c = c[:, area > 0]
    area = area[area > 0]

    def replay(send, steps, mirror=None, sign=0):
        flux = c[send].T.toarray()
        e = np.zeros((len(rows), len(send)))
        for _ in range(steps):
            assert not e[rim].any()
            flux -= c.T @ e / 3
            e += c @ (flux / (3 * area[:, None]))
            if mirror is not None:
                flux += sign * c[mirror].T.toarray() * e[mirror, np.arange(len(send))]
            yield e

    all_slots = [slots[n, k] for n in sorted(taps) for k in range(3)]
    responses = np.stack([e[all_slots].T for e in replay(all_slots, 3)])
    tours = []
    for x, receivers in taps.items():
        for y, (t, k, block) in receivers.items():
            if y <= x:
                continue
            a = 3 * sorted(taps).index(x)
            b = 3 * sorted(taps).index(y)
            signal = responses[:t, a : a + 3, b : b + 3]
            assert (abs(signal[:-1]) < 1e-13).all()
            np.testing.assert_allclose(
                signal[-1], np.array(block, float), atol=1e-13, rtol=0
            )
            i, j = np.unravel_index(abs(signal[-1]).argmax(), (3, 3))
            tours.append((slots[x, i], slots[y, j], t, float(k) ** 2))
    assert len(tours) == 106
    # Stop each signed trial at its tested first echo. No assumption on
    # distant reflections after that write enters the check.
    for length in (1, 2, 3):
        matched = [(x, y, v) for x, y, t, v in tours if t == length]
        send, mirror, peak = map(list, zip(*matched, strict=True))
        response = []
        for sign in (-1, 1):
            series = replay(send, 2 * length, mirror, sign)
            response.append(np.stack([e[send, np.arange(len(send))] for e in series]))
        mixed = (response[1] - response[0]) / 2
        assert np.max(abs(mixed[:-1])) < 2e-13
        np.testing.assert_allclose(mixed[-1], peak, atol=2e-13, rtol=0)
