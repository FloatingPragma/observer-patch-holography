"""Cross-check a shared clock on the candidate's bundled whole histories."""
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys

import numpy as np
import pytest

from .books import decode, dependencies
from .test_clock import check_initial


@pytest.mark.skipif(sys.platform != "linux", reason="Uses the candidate's C11 service on Linux")
def test_native_crossing():
    from model.candidate_laws.level_indexed_repair import Settlement, prepare
    from model.candidate_laws.level_indexed_repair.engine import FIELDS
    from model.candidate_laws.level_indexed_repair.reference import run

    frames = Path(__file__).with_name("books.jsonl").read_text().splitlines()
    bank = None
    for frame in map(json.loads, frames):
        opening = prepare(0, placement=12, stock=4 if bank is None else 1)
        if bank is not None:
            opening.hand[:] = bank.hand
            np.add.at(opening.stock, frame["setting"]["grants"], 1)
        primary = Settlement(opening).advance()
        if bank is None:
            bank = primary
        reverse = Settlement(opening).advance(reverse=True)
        for name in FIELDS:
            assert np.array_equal(getattr(primary, name), getattr(reverse, name)), name
        for name, value in run(opening).items():
            assert np.array_equal(getattr(primary, name), value), name
        assert [primary.words(i).tobytes().hex() for i in range(38)] == frame["books"]


def test_candidate_histories():
    directory = Path(__file__).resolve().parents[3]/"candidate_laws"/"level_indexed_repair"/"fixtures"
    release = json.loads((directory/"release.json").read_bytes())
    assert release["release"] == "20261227-lir-v1"
    for level in (0, 1):
        run, = (r for r in release["runs"] if r["run"] == f"LIR-01-WHOLE-L{level}")
        path = directory/run["file"]
        assert sha256(path.read_bytes()).hexdigest() == run["fileSHA256"]
        with np.load(path, allow_pickle=False) as data:
            active = int(data["active"].sum())
            near = data["near"][:active].tolist()
            start = data["start"]
            words = [data["tape"][start[i]:start[i+1]].tobytes() for i in range(active)]
            check_initial(near, words, level)
            if level == 1:
                check_pair(*decode(near, words))


PAIRS = list(combinations(range(4), 2))


def groups(tips, order, source):
    """Propagate four bits each way. A tip belongs to neither of its own cones."""
    tip = {event: 1 << k for k, event in enumerate(tips)}
    past, future = {}, {}
    for event in order:
        i, k = event
        prev = (i, k-1)
        pay = source.get(event)
        past[event] = past.get(prev, 0) | tip.get(prev, 0) | past.get(pay, 0) | tip.get(pay, 0)
    cells = {key: set() for key in PAIRS}
    for event in reversed(order):
        i, k = event
        after = future.get(event, 0)
        if past[event] and after:
            left = past[event].bit_length()-1
            right = (after & -after).bit_length()-1
            cells[left, right].add(event)
        signal = after | tip.get(event, 0)
        if k:
            future[i, k-1] = future.get((i, k-1), 0) | signal
        if event in source:
            pay = source[event]
            future[pay] = future.get(pay, 0) | signal
    assert all(cells.values())
    return [cells[key] for key in PAIRS]


def check_pair(books, source):
    order = list(dependencies(books, source).static_order())
    link = sorted((pay, take) for take, pay in source.items() if pay[0] == 7 and take[0] == 0)
    assert len(link) == 195
    for start, send, hear in [(0, [3, 6, 9, 12], [1, 4, 7, 10]),
                              (116, [351, 354, 357, 360], [349, 352, 355, 357])]:
        a, b = zip(*link[start:start+4], strict=True)
        for tips, expected in [(a, send), (b, hear)]:
            assert [sum(s < 0 for _, s in books[i][:k+1]) for i, k in tips] == expected
        A, B = (groups(tips, order, source) for tips in (a, b))
        assert A[2] == B[2]
        if start == 0:
            assert len(A[2]) == 43
            # There is a common positive assignment. Only this window is fitted.
            target = [81, 1134, 4050, 81, 1134, 81]
            weights = {}
            for i, (x, y) in enumerate(zip(A, B, strict=True)):
                shared = x & y
                assert shared
                w = Fraction(target[i] - int(i != 2), len(shared))
                weights.update(dict.fromkeys(shared, w))
            for cell in [A[0]-set.union(*B), B[5]-set.union(*A),
                         A[1]&B[0], A[3]&B[1], A[4]&B[3], A[5]&B[4]]:
                assert cell
                weights.update(dict.fromkeys(cell, Fraction(1, len(cell))))
            for cells in (A, B):
                assert [sum(weights[x] for x in cell) for cell in cells] == target
        else:
            # Both inclusions concern actual sets of entries, not just totals.
            assert (A[4] | A[5]) <= (B[3] | B[4] | B[5])
            assert (B[0] | B[1]) <= (A[0] | A[1] | A[3])
            lower = Fraction(6**4 - 3**4, 5**4)
            upper = Fraction(6**4, 6**4 - 3**4)
            assert lower > upper
