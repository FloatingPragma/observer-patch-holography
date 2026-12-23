"""Local error, timing and transport controls for the packet clock."""

from itertools import combinations
from pathlib import Path
import json

import numpy as np
import pytest

from . import code, ordinal, propagation, replay
from .replay import fresh
from .. import law
from ..screen import Screen
from ..local_protocol import LocalProtocol


def test_replay():
    assert replay.collect() == json.loads(
        Path(__file__).with_name("receipts.json").read_text(encoding="utf-8")
    )


def test_any_pair_and_rejection():
    for odd in (False, True):
        for mean in (False, True):
            assert all(
                code.minor(odd, mean, i, j) for i, j in combinations(range(4), 2)
            )
    home = next(replay.old_books())[2]
    with pytest.raises(ValueError):
        ordinal.position(home)
    with pytest.raises(ValueError):
        ordinal.position(((0, 0, 0),) * 6)
    with pytest.raises(ValueError):
        code.decode(True, home)
    assert code.decode(True, [None, None, None, home[0]]) is None
    assert code.extend(True, 0, 1, (0, 0, 0), (1, 0, 0))[2] == (5, 6, 6)
    assert code.extend(True, 2, 3, (0, 0, 0), (1, 0, 0)) is None
    # Where every triplet vanishes, an absent position is not identifiable.
    # This is an algebra control and not an allowed Hinge opening.
    assert len(list(code.locate(((0, 0, 0),) * 7))) == 8


def test_long_gap_and_one_band():
    for seed, rev, h in [(14130019, False, 2), (14130021, True, 0)]:
        book = fresh(seed, rev, 256)[h]
        assert ordinal.advance(book[:6]) is None
        assert ordinal.position(book[-6:]) - ordinal.position(book[:6]) == 250
        assert ordinal.position(book[111:117]) - ordinal.position(book[2:8]) == 109


def test_independent_law_execution():
    s = Screen(0)
    for seed, rev in ((14130012, True), (14130019, False)):
        order = np.arange(s.n_corners)[::-1] if rev else None
        signs, _, counts = law.settle(
            s, law.opening(s, seed), root=7 if rev else 0, rank=order
        )
        words = law.start(s, counts).astype(object)
        homes = fresh(seed, rev)
        for t in range(128):
            words = law.step(s, signs, words)
            assert words.tolist() == [list(book[t]) for book in homes]


def delay(seed, last):
    s = Screen(0)
    p = LocalProtocol(s, law.opening(s, seed), 8)
    while not all(p.decisions):
        for c in range(s.n_corners):
            p.commit(c)
    order = list(range(20))
    receiver = int(s.across[0, 0])
    slot = int(s.back[0, 0])
    index = 0
    trace = []
    local = [[] for _ in range(20)]
    for t in range(8):
        sources = order[1:] + [0] if last and t == 2 else order
        for h in sources:
            assert p.send(h)
            local[h].append("reply")
            if h == 0 and t == 2:
                trace.append(index)
            index += 1
        for h in order:
            for k in range(3):
                assert p.deliver(h, k)
                local[h].append((k, p.inbox[h][k].arrivals[-1]))
                if (t == 1 and h == 0 and k == 2) or (
                    t == 2 and h == receiver and k == slot
                ):
                    trace.append(index)
                index += 1
    return local, (trace[1] - trace[0], trace[2] - trace[1])


def test_queue_split():
    for seed in (14130010, 14130019):
        early, (a, b) = delay(seed, False)
        late, (c, d) = delay(seed, True)
        assert early == late
        assert c - a == b - d == 19
        proof = fresh(seed, False, 8)
        for h, events in enumerate(early):
            for t, triplet in enumerate(proof[h]):
                assert events[4 * t + 1 : 4 * t + 4] == list(enumerate(triplet))


def test_changed_source():
    result = propagation.collect()
    assert result == json.loads(
        Path(__file__).with_name("propagation.json").read_text(encoding="utf-8")
    )
    for name, row in result["opposite"].items():
        flat = name.endswith("flat")
        assert row["square"] == (-1 if flat else 1)
        assert row["counts"].get("means_0", 0) == (
            Screen(int(name[0])).n_homes if flat else 0
        )
    for name, row in result["lifts"].items():
        assert row["square"] == (-1 if name.endswith("flat") else 1)


def test_emitter_and_listener_marks():
    from random import Random

    screen = Screen(0)
    expected = fresh(14130010, False, 128)
    offsets = set()
    for seed in (14130012, 14130019):
        rng = Random(seed)
        p = LocalProtocol(screen, law.opening(screen, 14130010), 128)
        tasks = [("commit", (c,)) for c in range(screen.n_corners)]
        tasks.extend(("send", (h,)) for h in range(screen.n_homes))
        tasks.extend(("deliver", (h, k)) for h, k in np.ndindex(screen.n_homes, 3))
        marks = {(h, k): [] for h, k in np.ndindex(screen.n_homes, 3)}
        while True:
            rng.shuffle(tasks)
            advanced = False
            for name, args in tasks:
                if not getattr(p, name)(*args):
                    continue
                advanced = True
                if name == "deliver":
                    h, k = args
                    counts = [len(lane.arrivals) for lane in p.inbox[h]]
                    source = counts[k] - 1
                    local = min(counts)
                    assert source == len(marks[h, k])
                    offsets.add(local - source)
                    marks[h, k].append(local)
            if not advanced:
                break
        for (h, k), timeline in marks.items():
            assert len(timeline) == 128
            assert p.inbox[h][k].arrivals == [x[k] for x in expected[h]]
            assert abs(timeline[-1] - timeline[0] - 127) <= 2
    assert offsets <= {-1, 0, 1}
