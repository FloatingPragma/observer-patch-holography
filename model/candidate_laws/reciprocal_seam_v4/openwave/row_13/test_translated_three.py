"""Cross-check the word sum by the other solver's even and odd colour blocks."""

from itertools import product
import json

import numpy as np

from . import fragment_flight, translated_three as experiment


def test_certified_rounding():
    data = json.loads(experiment.OUT.read_bytes())
    assert data == experiment.receipt()
    assert data["CCL"]["witness"] > 400_000_000
    assert data["CCL"]["three_level_witness"] > 70_000_000
    assert data["CCL"]["two_level_ceiling"] < -165_000_000
    assert data["CLC"]["witness"] < -1_500_000_000


def test_two_symmetry_sectors_and_actual_meter():
    data = json.loads(experiment.OUT.read_bytes())
    _, schedule, _ = fragment_flight.work_order.chart()
    sites, delta, phase, layers = fragment_flight.prepare(208, 231, schedule)
    start = np.flatnonzero((sites == (220, 221, 222)).all(axis=1))
    psi = np.zeros((len(sites), 6), complex)
    psi[start] = np.hstack([np.eye(3)] * 2)
    for t in range(49):
        turn = layers[t % 7]
        for boundary in turn[2]:
            assert not psi[boundary].any()
        fragment_flight.visit(psi, phase, turn)

    block = len(sites) // 3
    address = {(tuple(pos), i // block): i for i, pos in enumerate(sites)}
    for tag, k, x in (("CCL", 2, (220, 221, 222)), ("CLC", 1, (220, 222, 221))):
        record = data[tag]
        e0 = 5601 + delta[start[k]]
        assert e0 == record["price_rungs"]
        readings, costs = [], []
        for d in product((-3, 3), repeat=3):
            word = tuple(a + b for a, b in zip(x, d, strict=True))
            ordered = tuple(sorted(word))
            i = address[ordered, ordered.index(word[-1])]
            exchange = 1 if word[0] < word[1] else -1
            readings.append((psi[i, k] + exchange * psi[i, k + 3]) / 2)
            assert experiment.price(word) == 5601 + delta[i]
            costs.append(5601 + delta[i] - e0)
        a = np.asarray(readings)
        scale = data["scale"]

        def check(actual, key):
            expected = np.asarray(record[key]) / scale
            np.testing.assert_allclose(actual, expected, atol=1e-11, rtol=0)

        check(abs(a) ** 2, "placements")
        cross = a[0].conjugate() * a[-1]
        check([cross.real, cross.imag], "cross")
        q = np.vdot(a, a).real
        check(q, "eight")

        # Give label 1 at station 223 the selected phase, then apply the
        # plus sign of the involution exchanging the two three-site blocks.
        def compare(words, zeta=(-12 - 5j) / 13):
            z = words.copy()
            z[4:] *= zeta
            plus = (z + z[::-1]) / 2
            return np.sum(abs(plus[[0, 7]]) ** 2)

        check(compare(a), "coherent")
        check(2 * compare(a) - q, "witness")
        # Do the switch bookkeeping directly, leaving a column per final
        # bank level. Incoherence keeps a separate initial-level record.
        assert (costs[0], costs[-1]) == (21, -21)
        storage = np.zeros((8, 17690), complex)
        mixed = 0
        for b, weight in zip((12000, 12042, 12084), (1, 2, 1), strict=True):
            branch = np.zeros_like(storage)
            branch[np.arange(8), b - np.asarray(costs)] = a * np.sqrt(weight) / 2
            mixed += compare(branch)
            storage += branch
        np.testing.assert_allclose(
            np.sum(abs(storage) ** 2, axis=1), abs(a) ** 2, atol=1e-16, rtol=0
        )
        check(mixed, "dephased")
        check(compare(storage), "three_level")
        check(2 * compare(storage) - q, "three_level_witness")
        assert 2 * mixed - q < 0
        if tag == "CCL":
            assert 2 * compare(storage, -1) - q < -2e-7
            # Even choosing the best phase for equal amplitudes 42 apart
            # cannot pass with a two-level bank.
            check(abs(cross) - np.sum(abs(a[1:-1]) ** 2), "two_level_ceiling")
