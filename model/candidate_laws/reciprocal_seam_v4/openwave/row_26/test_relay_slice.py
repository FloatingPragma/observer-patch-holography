"""Read a common cut of the uninterrupted 200-holder release.

The ordered list of incident contacts at each site fixes the product up to
swaps of disjoint gates. A cut including both ends of each retained contact
is therefore independent of its interleaving. On fresh copies we can read
the local lower probabilities at their own stops without stopping any other
site. This tests the cut, with no final alignment or clock interpolation.
"""

import json
import numpy as np

from ..threshold_readout.connected_scale import layer
from . import wide_push as w


def stops():
    receipt = json.loads(w.OUT.with_name("priority_echo.json").read_text())
    assert receipt["manifest"] == w.step.PIN and receipt["archive"] == w.step.DIGEST
    return np.array(receipt["with_departures"]["offset_twice"])


def test_both_or_neither_and_local_order():
    b = stops()
    layers, prefix = w.calendar()
    assert (len(b), len(layers), len(prefix)) == (200, 5, 11)

    def histories(t):
        seq = [[] for _ in b]
        tears = 0
        for tick in range(1, (t - min(b)) // 2 + 1):
            for j in layers[(tick - 1) % 5]:
                keep = [2 * tick + b[i] <= t for i in (j, j + 1)]
                tears += int(keep[0] != keep[1])
                for i, yes in zip((j, j + 1), keep, strict=True):
                    if yes:
                        seq[i].append(j)
        return tears, seq

    assert histories(29)[0] == 54
    for s in (0, 1, 44):
        tears, seq = histories(30 + 10 * s)
        expected = [[] for _ in b]
        for bonds in layers * s + prefix:
            for j in bonds:
                expected[j].append(j)
                expected[j + 1].append(j)
        assert tears == 0 and seq == expected
        assert histories(31 + 10 * s) == (0, expected)
        assert np.count_nonzero((31 - b) // 2 != (30 - b) // 2) == 93


def test_raw_stops_against_alternating_reference():
    v, marked = w.prepare(22, 1)
    n = len(v)
    weight = np.linalg.norm(marked) ** 2
    layers, prefix = w.calendar()
    b = stops()
    times = (30 + 10 * 44 - b) // 2
    assert (min(times), max(times)) == (224, 246)
    taps = {int(t): np.flatnonzero(times == t) for t in np.unique(times)}
    order = [layers[i % 5] for i in range(max(taps))]
    blank = np.empty(n)
    hits = np.zeros(n)

    # Same inverse preparation, then every native write in order. Each
    # component has probe on rows and lower on columns.
    def turn(g, sign):
        j = np.asarray(g)
        move = (1 + sign * 1j) / 2 * (v[j] - v[j + 1])
        v[j] -= move
        v[j + 1] += move

    for g in reversed(prefix):
        turn(g, -1)
    for tick, g in enumerate(order, 1):
        turn(g, 1)
        if tick in taps:
            i = taps[tick]
            blank[i] = abs(v[i]) ** 2
    for column in marked.T:
        z = column.reshape(n, n).T.copy()
        for g in reversed(prefix):
            layer(z, g, inverse=True)
        for tick, g in enumerate(order, 1):
            layer(z, g)
            if tick in taps:
                i = taps[tick]
                hits[i] += np.sum(abs(z[:, i]) ** 2, axis=0)
    live = (blank + hits) / (1 + weight)
    old = json.loads(w.OUT.read_text())["trials"][0]
    assert old["phase"] == 1 and old["cells"] == 22
    for law in (live, blank):
        np.testing.assert_allclose(law.sum(), 1, atol=2e-13, rtol=0)
    shift = (live - blank) @ (np.arange(n) - w.LOWER - 0.5)
    np.testing.assert_allclose(shift, old["aligned"][44], atol=2e-12, rtol=0)
    assert abs(shift - old["raw"][44]) > 0.003
    relay = json.loads(w.OUT.with_name("relay_slice.json").read_text())["profiles"][0]
    assert relay["phase"] == 1 and relay["cells"] == 22
    np.testing.assert_allclose(
        live - blank, relay["distribution_change"], atol=2e-14, rtol=0
    )

    # The saved aligned reading is a mean. Check every slot separately
    # against the alternating reference that produced it.
    reference = w.prepare(22, 1)
    for _ in range(44):
        for j in (0, 1):
            reference = w.apply(reference, range(j, n - 1, 2))
    ref_blank = abs(reference[0]) ** 2
    np.testing.assert_allclose(blank, ref_blank, atol=2e-14, rtol=0)
    np.testing.assert_allclose(
        live, ref_blank + w.delta(reference, weight), atol=2e-14, rtol=0
    )
