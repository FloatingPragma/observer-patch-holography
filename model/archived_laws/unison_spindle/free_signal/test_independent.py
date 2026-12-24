"""Check the conditional count and reopen one complete unpulsed settlement."""

from hashlib import sha256
from itertools import product
import json

import numpy as np

from ...chime import sphere
from ...unison import candidate
from ...unison_loom import reader
from .. import clock_trial
from ..conditional_entropy import generate
from . import read


def test_exterior_kernel():
    """Enumerate the two local fair decisions. No extra observations enter."""
    layers = sphere._layers([(0, 1), (0, 2)], [[1, 2], [0], [0]], False)
    for q, x, c, d in product((-1, 1), range(2), range(3), range(3)):
        counts = np.zeros(3, int)
        for bits in product(range(2), repeat=2):
            loads = np.array([1 + q * x, c, d], dtype=np.uint8)
            words = sphere._pass(loads, layers, np.array(bits, dtype=np.uint8))
            # Read the new load at the second outside partner, not at home.
            y = int(words[2, 0]) // 3 % 3
            assert y == loads[2] == words[0, 1] % 3
            counts[y] += 1
        k = 1 + q * x + c + 2 * d
        assert counts @ np.arange(3) == k
        np.testing.assert_array_equal(
            read.kernel(np.full(3, k), np.arange(3)), counts / 4
        )


def conflicts(visits, order, ind):
    """Propagate launch labels forwards in the original ballot order."""
    owner = {}
    for (a, b), edge in zip(order, ind, strict=True):
        if visits[a][0] == b and visits[b][0] == a:
            owner[a] = owner[b] = edge
    edges = sorted(set(owner.values()))
    exclude = {edge: set() for edge in edges}
    tags = [set() for _ in visits]
    for (a, b), edge in zip(order, ind, strict=True):
        if owner.get(a) == edge:
            assert owner[b] == edge and not tags[a] and not tags[b]
            tags[a] = tags[b] = {edge}
            continue
        for h, other in ((a, b), (b, a)):
            if h in owner:
                for source in tags[other]:
                    exclude[owner[h]].add(source)
                    exclude[source].add(owner[h])
        tags[a] = tags[b] = tags[a] | tags[b]
    return exclude


def test_opening_and_partner_records():
    key = "L2-826093"
    root = generate.HERE
    book = (root / "spindle.json").read_bytes()
    assert (
        sha256(book).hexdigest()
        == "60387bd7af392ac3c32bea115c64988114cf914d4c637d4ad2f3a92346c12aee"
    )
    info, tape, _ = clock_trial.read(
        root / "sample" / "spindle", key, json.loads(book)[key]
    )
    mesh = reader.layout(info)
    visits, order, ind, _, _ = candidate.appointments(info)
    np.testing.assert_array_equal(order, mesh.pair[ind])
    exclude = conflicts(visits, order, ind)
    assert len(exclude) == 59
    assert sum(e in conflict for e, conflict in exclude.items()) == 1
    # Earliest legal service. Open each write before inspecting its decisions.
    schedule = sphere._layers(order, visits, False)
    loads = np.array(info["initial_loads"], dtype=np.uint8)
    log = sphere._codes(info).reshape(mesh.n, -1, 3)
    odd = np.zeros_like(tape["lo"], dtype=bool)
    expected = {k: [] for k in ("t", "e", "q", "X", "c", "d", "Y")}
    for t in range(info["passes"]):
        totals = loads[mesh.pair].sum(axis=1).astype(int)
        odd[t] = totals % 2 == 1
        chosen = []
        for e, conflict in exclude.items():
            if odd[t, e] and e not in conflict and conflict.isdisjoint(chosen):
                chosen.append(e)

        win = tape["lo"][t] > tape["hi"][t]
        words = sphere._pass(loads, schedule, win[ind].astype(np.uint8))
        np.testing.assert_array_equal(words, log[:, t])
        for e in chosen:
            a, b = mesh.pair[e]
            q = totals[e] - 2
            x = int(win[e] == (q == 1))
            assert int(words[a, 0]) // 3 % 3 == 1 + q * x
            assert int(words[b, 0]) // 3 % 3 == 1 + q * (1 - x)
            for name, value in zip(("t", "e", "q", "X"), (t, e, q, x), strict=True):
                expected[name].append(value)
            outside = []
            for h in (a, b):
                first, last = visits[h][1:]
                u = int(log[first, t, visits[first].index(h)])
                v = int(log[last, t, visits[last].index(h)])
                outside.append((u // 27, v // 27, v // 3 % 3))
            for name, values in zip(("c", "d", "Y"), zip(*outside), strict=True):
                expected[name].append(values)
    np.testing.assert_array_equal(loads, info["final_loads"])
    assert expected["e"]
    t, e = read.select(mesh, odd)
    np.testing.assert_array_equal(t, expected["t"])
    np.testing.assert_array_equal(e, expected["e"])
    observed = read.measure(info, tape)
    for name, values in expected.items():
        np.testing.assert_array_equal(observed[name], values)
