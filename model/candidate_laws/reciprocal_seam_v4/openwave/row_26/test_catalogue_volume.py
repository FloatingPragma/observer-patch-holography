"""Check the matched release, the stationary controls and geometric sign."""

import json
from math import log

import numpy as np

from . import catalogue_volume as m


def panels():
    path = m.ROOT / "slice202/long_13952.json"
    for t in json.loads(path.read_bytes())["panels"].values():
        yield m.sectors(t)


def test_assigned_comparisons():
    report = m.run()
    assert report == json.loads(m.OUT.read_bytes())
    assert report["later_increase"] == 102962 and report["later_decrease"] == 61630
    assert len(report["panels"]) == 12
    for t in report["panels"].values():
        assert t["loaded"][0] == t["blank"][0]
        assert t["blank"][1] == 0 and min(t["loaded"]) > 0.249 * m.UNIT
        assert 0.34678 < t["gain"] / m.UNIT < 0.47755
        assert abs(t["later_lower_shift"]) > 0.01293 * m.UNIT
    # Ternary entropy continuity on both arms, all three probabilities accurate.
    z = 1.5e-4
    loss = 2 * (m.entropy((z, 1 - z)) + z * log(2))
    assert 0.34678 - loss > 0.3435


def reduced(s, rho, seats):
    labels = [tuple(w[i] for i in seats) for w in s.words]
    basis = sorted(set(labels))
    out = np.zeros((len(basis),) * 2)
    for a, u in enumerate(s.words):
        for b, v in enumerate(s.words):
            if all(i in seats or u[i] == v[i] for i in range(3)):
                out[basis.index(labels[a]), basis.index(labels[b])] += rho[a, b]
    return out


def test_stationary_controls():
    for s, b in panels():
        even, odd = m.embed(s, b)
        e, o = even @ even.T / 3, odd @ odd.T / 3
        vac = np.eye(3) / 3
        for i in (0, 1):
            swap = np.eye(6)[s.swaps[i]]
            bare = np.eye(3)[b.swaps[i]]
            assert np.linalg.norm(swap @ even - even @ bare) < 1e-13
            for rho, rate in ((e, 1 / 3), (o, 2 / 3), ((e + o) / 2, 1 / 2)):
                assert np.linalg.norm(rho @ swap - swap @ rho) < 1e-13
                assert abs((1 - np.trace(rho @ swap)) / 2 - rate) < 1e-13
        for seats in [(0,), (0, 1), (0, 2)]:
            loaded = reduced(s, e, seats)
            empty = reduced(b, vac, seats)
            delta = m.entropy(np.linalg.eigvalsh(loaded)) - m.entropy(
                np.linalg.eigvalsh(empty)
            )
            assert abs(delta - 2 * log(2) / 3) < 1e-13
        # Complete support has equal entropy if the neutral order stays coherent.
        assert abs(m.entropy(np.linalg.eigvalsh(e)) - log(3)) < 1e-13
        assert abs(m.entropy(np.diag(e)) - log(6)) < 1e-13


def test_history_and_outside_reader():
    for s, b in panels():
        _, odd = m.embed(s, b)
        for k in (0, 1):
            for hit in (True, False):
                # Condition on a cut before the next questions. Keep joint rates.
                def chain(a, v):
                    positions = np.array(a.words) == 5
                    y = a.evolve(4, v) * (positions[:, k + 1] == hit)
                    g = np.column_stack([a.evolve(7, c) for c in np.eye(len(y))])
                    return abs(g @ y) ** 2 @ positions

                sharp = chain(s, s.launch())
                witness = chain(b, b.launch()) + chain(s, odd @ b.launch())
                assert np.max(abs(2 * sharp - witness)) < 1e-13
        # Independent load readout of total upper occupancy separates the two.
        for a, v, expected in (
            (s, s.launch(), 1),
            (s, odd @ b.launch(), 1),
            (b, b.launch(), 0),
        ):
            rates = abs(a.evolve(11, v)) ** 2 @ (np.array(a.words) == 4)
            assert abs(sum(rates) - expected) < 1e-13
