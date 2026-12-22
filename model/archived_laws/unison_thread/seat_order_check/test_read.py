"""Check the extraction, independent covers, ordered reachability and field score."""

from itertools import combinations
import json

import numpy as np
import pytest

from . import packet, read


def test_all_seals_and_tails():
    expected = json.loads((packet.HERE / "result.json").read_bytes())
    records = json.loads(packet.BOOK.read_bytes())["cases"]
    assert list(expected) == list(records) == [str(x) for x in range(1981001, 1981017)]
    for key, data in read.deliveries():
        item = records[key]
        left, right = item["seals"]
        assert (left["receiver"], right["receiver"]) == (0, 79)
        assert left["active_sha256"] == right["active_sha256"]
        words = data["words"]
        assert words.shape == (item["writes"], 80, 3)
        np.testing.assert_array_equal(data["opening"], words[0, :, 0] // 27)
        assert sorted(data["ranks"]) == list(range(80))
        np.testing.assert_allclose(data["divergence"].sum(1), 0, atol=1e-11)
        load = words[:, :, -1] // 3 % 3
        np.testing.assert_array_equal(load[:-1], words[1:, :, 0] // 27)
        a = (load == 0).sum(1)
        b = (load == 2).sum(1)
        assert np.all((a[:-1] > 0) & (b[:-1] > 0))
        assert min(a[-1], b[-1]) == 0
        assert np.all(a - b == a[0] - b[0])
        tail = np.flatnonzero((a == 1) & (b == 1)) + 1
        result = read.case(data)
        reference = expected[key]
        if tail.size:
            assert key in ("1981003", "1981008")
            assert tail.tolist() == list(range(result["first"], len(words)))
            assert result.pop("response") == pytest.approx(
                reference.pop("response"), abs=1e-10
            )
        else:
            assert not result["eligible"] and a[0] != b[0]
        assert result == reference


def brute(ranks, peers):
    """Check every two-address set independently against the ballot order."""
    constraints = []
    for i, row in enumerate(peers.tolist()):
        for a, b in combinations(sorted(row, key=lambda j: -int(ranks[j])), 2):
            if row.index(b) < row.index(a):
                constraints.append({i, a, b})
    out = set()
    for a, b in combinations(range(len(ranks)), 2):
        if all(a in z or b in z for z in constraints):
            out.update([(a, b), (b, a)])
    return out


def origins(table):
    # Advance simultaneous reciprocal contacts. Union all possible source sets.
    rows = table.tolist()
    n = len(rows)
    origins = [{i} for i in range(n)]
    while any(rows):
        ready = [
            (i, r[0])
            for i, r in enumerate(rows)
            if r and i < r[0] and rows[r[0]][0] == i
        ]
        assert ready
        for i, j in ready:
            origins[i] = origins[j] = origins[i] | origins[j]
            rows[i].pop(0)
            rows[j].pop(0)
    return origins


def independent_filter(sets, labels):
    rows = sets.copy()
    transitions = []
    for i, peers in enumerate(labels[:-1]):
        sources = origins(peers)
        pairs = [
            ((a, b), (x, y))
            for a, b in rows[i]
            for x, y in rows[i + 1]
            if a in sources[x] and b in sources[y]
        ]
        transitions.append(pairs)
        rows[i + 1] = {q for p, q in pairs}
    forward = rows.copy()
    for i in reversed(range(len(transitions))):
        rows[i] = {p for p, q in transitions[i] if q in rows[i + 1]}
    return forward, rows


@pytest.mark.parametrize("key", ["1981003", "1981008"])
def test_independent_reader(key):
    data = dict(read.deliveries())[key]
    start = read.first_close(data["words"])
    labels = data["lab"][start:]
    ranks = data["ranks"]
    stages, request = read.orders(ranks, labels)
    candidates = [brute(ranks, row) for row in labels]
    assert candidates == stages["inversions"]
    assert independent_filter(candidates, labels) == (
        stages["forward"],
        stages["orders"],
    )
    i, a, b = request
    assert i == next(j for j, row in enumerate(candidates) if len(row) == 2)
    bit = int(data["words"][start + i - 1, a, -1]) // 3 % 3 - 1
    forward, full = read.orient(candidates, labels, request, bit)
    _, reverse = read.orient(candidates, labels, request, -bit)
    assert reverse == [{(b, a) for a, b in row} for row in full]
    candidates[i] = {(a, b) if bit == 1 else (b, a)}
    assert independent_filter(candidates, labels) == (forward, full)

    # Anchor the last potential at zero, solve the remaining linear equations.
    mask = np.array([len(row) == 1 for row in full])
    q = np.zeros((int(mask.sum()), 80))
    for j, row in enumerate(row for row in full if len(row) == 1):
        ((p, m),) = row
        q[j, p] = 1
        q[j, m] = -1
    q -= q.mean(0)
    inc = np.zeros((80, 120))
    inc[data["edges"][0], np.arange(120)] = 1
    inc[data["edges"][1], np.arange(120)] = -1
    pot = np.linalg.solve((inc @ inc.T)[:-1, :-1], q[:, :-1].T).T
    weight = np.square(pot @ inc[:-1]).sum()
    y = data["divergence"][start:][mask, :-1]
    gain = (pot * (y - y.mean(0))).sum() / weight
    z = gain * np.sqrt(weight / 3)
    measured = read.case(data)["response"]
    assert measured["z"] == pytest.approx(z, abs=1e-10)
    assert measured["reverse_z"] == pytest.approx(-z, abs=1e-10)
    assert measured["gain"] == pytest.approx(gain, abs=1e-10)
    assert measured["unit_log_vs_zero"] == pytest.approx(
        (gain - 0.5) * weight / 3, abs=1e-10
    )
