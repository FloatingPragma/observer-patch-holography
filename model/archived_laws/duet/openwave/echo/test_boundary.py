"""Independent clocks, face sensitivity and a hidden-pulse counterexample."""

from collections import Counter

import numpy as np

from . import boundary as b
from . import reversal as r


def test_archive():
    data = b.verify()
    t = data["times"]
    assert t["all"]["two"] == [386, 205, 77, 18, 4]
    assert t["kept"]["two"] == [15, 3, 0, 0, 0]
    assert t["all"]["max_abs"] < 0.041
    assert t["kept"]["max_abs"] < 0.045
    assert t["mixed"]["max_abs"] > 0.22
    assert data["flux"]["different"] == 15833
    assert data["flux"]["unanimous"] == 8618


def test_independent_incoming_and_reordered():
    # For each source separately propagate one Boolean through the
    # published lists and compare all first arrivals and round trips.
    groups = b.design()[2]
    for k, h in enumerate(b.archive.journal()):
        if k >= 4:
            break
        rows = [
            (*groups[t, i, j], a, c) for t, i, j, a, c, *_ in h["packets"][h["start"] :]
        ]
        for mode in range(3):
            H, T, R = b.timings(rows, mode)
            for source in range(1, 20):
                toward = {source}
                out = {0}
                back = set()
                q = ready = 0
                first = None
                for actors, _, a, c in rows:
                    q += int(0 in actors)
                    ready += int(0 in actors and a & 1)
                    if mode and (a if mode == 2 else c).bit_count() != len(actors):
                        continue
                    if toward.intersection(actors):
                        toward.update(actors)
                    if first is None and 0 in toward:
                        first = q
                    if back.intersection(actors):
                        back.update(actors)
                    if out.intersection(actors):
                        out.update(actors)
                        if source in out:
                            back.add(source)
                    if 0 in back:
                        break
                assert (first, q, ready) == (
                    H[source - 1],
                    T[source - 1],
                    R[source - 1],
                )
        levels = [0] * 20
        layers = {}
        for row in rows:
            n = 1 + max(levels[h] for h in row[0])
            for i in row[0]:
                levels[i] = n
            layers.setdefault(n, []).append(row)
        other = [r for layer in sorted(layers) for r in reversed(layers[layer])]
        for mode in range(3):
            assert b.timings(rows, mode) == b.timings(other, mode)


def test_signed_controls_and_noise():
    quiet, plus, minus = r.verify()["trials"]
    assert all(not any(x["links"]) for x in quiet["scans"])
    for row in (plus, minus):
        sums = row["scans"][1]["sums"]
        assert (sums[7], sums[10]) == (-row["sign"], row["sign"])
    _, D, C, _, _ = r.frame()
    # At every holder the six possible incident reserve approvals
    # have zero mean signed response and unit total second moment.
    for home in D:
        increments = [np.zeros(12, dtype=int)] * 3 + [
            -home[e] * C[e] for e in np.flatnonzero(home)
        ]
        assert Counter(map(int, np.sum(np.square(increments), axis=0))) == {0: 9, 2: 3}
        assert not np.sum(increments, axis=0).any()


def test_hidden_fields_change_the_inference():
    # Realize the quiet external scans with electric pulses BETWEEN
    # measurements. This control applies to the field dictionary only.
    _, D, C, _, _ = r.frame()
    gram = D.T @ D
    projection = np.linalg.pinv(gram) @ gram
    lift = (3 - 5**0.5) * projection - gram
    v = -np.linalg.pinv(gram) @ lift
    zero = np.zeros_like(v)
    B = np.zeros_like(D, dtype=float)
    readings = [zero, v, zero, -3 * v, zero]
    currents = []
    for E, following in zip(readings[:-1], readings[1:], strict=True):
        B -= D @ E
        currents.append(D.T @ B + E - following)
        np.testing.assert_allclose(C.T @ E, 0, atol=2e-13)
    for sign, part in [(1, currents[:2]), (-1, currents[2:])]:
        np.testing.assert_allclose(sum(part), sign * lift, atol=2e-13, rtol=0)
