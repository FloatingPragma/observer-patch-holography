"""Check both orientations and a held turn against exact carrier predictions."""

from itertools import permutations
import json
from math import exp, sqrt

import numpy as np

from . import spoke_trial as s


def test_native_contact_and_blind_prediction():
    raw = json.loads(s.OUT.read_text())
    assert raw["names"]["X"] == 1370899717
    assert raw["ports"] == {"3": 1, "5": 3, "X": 10}
    assert raw["order"] == "53X" and raw["priority"] == {"3": 30, "5": 17, "X": 35}
    # Compare to the fresh-partner contraction and the independent 12-port Gram.
    t = s.turns(raw["ports"])
    for i, j in permutations(s.LETTERS, 2):
        route = raw["passages"][i + j]
        n = 1 if "4" in (i, j) else 2 if i + j in ("53", "3X", "X5") else 3
        assert len(route) == n
        op = s.channel(route, i, j)
        zero, mixed, half = s.means(op, t, i, j)
        d = 1 if n == 1 else 2 + 2 / sqrt(5)
        np.testing.assert_allclose(
            [zero, mixed], np.array([1, (9 - 4 * d) / 15]) / 2**n, atol=1e-13, rtol=0
        )
        if i + j == "X3":
            _, rev, half_rev = s.means(op, t, i, j, True)
            assert abs(half - half_rev) < 1e-13
            assert abs(2.25 - 3.75 * rev / zero - (2 - 2 / sqrt(5))) < 1e-12
            vals = 2 * np.array(raw["X3_mixed_half_then_reversed"]) / s.SHOTS - 1
            np.testing.assert_allclose(
                vals, [mixed, half, rev, half_rev], atol=s.ERR, rtol=0
            )
            assert vals[2] - vals[0] > 0.059


def test_rank_from_raw_replies():
    raw = json.loads(s.OUT.read_text())
    # Permit platform differences in binomial generators. Test the stored and
    # regenerated observations separately, using the same uncertainty band.
    for data in (raw, s.report()):
        hits = data["hits_idle_mixed"]
        assert 56 * exp(-s.SHOTS * (s.ERR - 2e-12) ** 2 / 2) < 4e-36
        assert min(2 * x / s.SHOTS - 1 for x, _ in hits.values()) > 0.1247
        err = 7.5 * s.ERR / 0.1247
        assert err < 0.0121
        d = s.survey(hits)
        np.testing.assert_allclose(d, data["squares_435X"], atol=6e-8, rtol=0)
        for bank in [np.triu(d, 1), np.triu(d.T, 1)]:
            a = bank[0, 1:]
            pair = (bank + bank.T)[1:, 1:]
            assert 3 - pair[0, 1] > 0.10
            g = (a[:, None] + a[None, :] - pair) / 2
            assert min(np.linalg.eigvalsh(g)) - 4 * err > 0.055


def test_disjoint_parked_compensators():
    rows = json.loads(s.guide_scale.OUT.read_bytes())["rows"]["1235"]
    by_name = {r[1]: r for r in rows}
    paths = {
        "3": [1370899760, 1370899763, 1370899762],
        "5": [1370901769, 1370901774, 1370901762],
        "X": [1370899725, 1370899727],
    }
    names = s.setup()["names"]
    used = set(names.values())
    for tip, chain in paths.items():
        row = by_name[names[tip]]
        flux = 2 if tip == "X" else 1
        for j in chain:
            assert j not in used
            used.add(j)
            peer = by_name[j]
            i = row[6:9].index(peer[0])
            k = peer[6:9].index(row[0])
            assert row[9 + i] == k and peer[9 + k] == i
            assert row[12 + i] == -peer[12 + k] != -128
            if j == chain[-1]:
                assert -flux == -3
            else:
                flux += 1
            row = peer
