"""Separate scan from upper endpoints of the three pinned L3 packets."""

from collections import Counter
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path

import numpy as np
import pytest

from model.candidate_laws.unison_thread.seat_joint import ordinary

HERE = Path(__file__).parent
DATA = HERE.parent / "seat_stock" / "data"
SAVED = json.loads((HERE / "ordinary.json").read_bytes())
KEYS = ["L3-1503001", "L3-1513001", "L3-1663001"]


def unpack(key):
    meta = json.loads((DATA / "manifest.json").read_bytes())[key]
    path = DATA / (key + ".npz")
    assert sha256(path.read_bytes()).hexdigest() == meta["file"]
    assert [s["receiver"] for s in meta["seals"]] == [0, 1279]
    assert len({s["active_sha256"] for s in meta["seals"]}) == 1
    with np.load(path) as packet:
        slots = packet["slots"]
        assert slots.min() >= 0 and slots.max() < 6
        order = np.array(list(permutations(range(3))), dtype="i1")[slots]
        lab = np.empty(order.shape, dtype=np.int16)
        np.put_along_axis(lab, order, packet["neighbors"][None], axis=2)
        w = packet["words"]
    assert all(s["last_repair"] == len(w) for s in meta["seals"])
    return w, lab


def reverse(w, lab):
    # Work from the incoming feeder words, independently of the selection
    # from earlier outputs. Read the central event on the upper side.
    for t in range(len(w)):
        last = lab[t, :, 2]
        mid = lab[t, :, 1]
        a = np.arange(len(mid))
        eligible = (
            (a > last)
            & (last[last] == a)
            & (last[mid] == a)
            & (last[mid[last]] == last)
        )
        for b in np.flatnonzero(eligible):
            i = last[b]

            def feeder(h):
                k = mid[h]
                code = int(w[t, k, 2])
                # Neither endpoint belongs to a reciprocal middle pair.
                assert lab[t, k, 2] == h and mid[k] != h
                return code // 27 + code // 9 % 3

            total = feeder(i)
            if total not in (1, 3) or total != feeder(b):
                continue
            before, peer, after, other = (
                int(w[t, b, 2]) // m % 3 for m in (27, 9, 3, 1)
            )
            word = 27 * peer + 9 * before + 3 * other + after

            def at(h, gain):
                k = mid[h]
                order = list(lab[0, k])
                neighbors = [j for j in order if j != h]
                quiet = all(w[t + 1, j, 0] // 27 == 1 for j in neighbors)
                end = int(w[t + 1, k, 0]) // 27
                middle = lab[t + 1, k, 1]
                target = gain == 1 if total == 1 else gain == -1
                if order[1] == h and quiet and end == 1:
                    # With all competing scores zero, the middle position
                    # distinguishes the two actual end loads of h.
                    assert (middle == h) == (w[t + 1, h, 0] // 27 == 1)
                return [
                    end,
                    order.index(h) + 1,
                    quiet,
                    middle,
                    end == 1 and middle == h,
                    target,
                ]

            yield [
                t + 1,
                i,
                b,
                mid[i],
                mid[b],
                total,
                word,
                at(i, before - after),
                at(b, after - before),
            ]


@pytest.mark.parametrize("key,n", zip(KEYS, [39, 52, 103], strict=True))
def test_start(key, n):
    rows = sorted(reverse(*unpack(key)))
    assert len(rows) == n
    assert rows == SAVED["runs"][key]["events"]
    assert ordinary.scan(key) == SAVED["runs"][key]


def test_coverage():
    rows = [x for key in KEYS for x in SAVED["runs"][key]["events"]]
    assert ordinary.summary(rows) == SAVED["pooled"]
    for k in (0, 1):
        observed = Counter(x[6] for x in rows if x[5] == 2 * k + 1)
        possible = set()
        for a in (k, k + 1):
            for b in (k, k + 1):
                for extra in (0, 1):
                    y = (a + b + extra) // 2
                    possible.add(27 * a + 9 * b + 3 * y + (a + b - y))
        assert set(observed) == possible and len(possible) == 6
    all_sides = [s for x in rows for s in x[-2:]]
    selected = [s for s in all_sides if s[1] == 2 and s[2]]
    assert len(selected) == 66
    assert Counter((s[4], s[5]) for s in selected) == {
        (False, False): 60,
        (True, True): 6,
    }
    assert sum((s[0] == 1) != s[5] for s in selected) == 22
    assert sum(s[4] != s[5] for s in all_sides) == 39
