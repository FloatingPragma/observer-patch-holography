"""Ask the shared arrival to reflect through the same six-site ring."""

from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PARENT = run_path(str(HERE.parent / "acquire.py"))
LAB, S, SERVICE = (PARENT[k] for k in ("LAB", "S", "SERVICE"))
DECODE = run_path(str(HERE.parent / "read.py"))["decode"]


def enroll(level):
    source = json.loads(
        gzip.decompress((HERE.parent / f"level{level}.json.gz").read_bytes())
    )
    hits = [DECODE(book, source)[1] for book in source["books"]]
    homes = [h for h in product(range(3), repeat=6) if LAB["SINGLE"]["rooted"](h)]
    for j, (h, case) in enumerate(zip(homes, source["cases"], strict=True)):
        for when in ("early", "late"):
            index = case[when][0]
            if hits[index] == [(0, 14)]:
                yield j, h, when, [source["pages"][i] for i in source["books"][index]]


def acquire(level, width):
    mesh, names, loc, _, offsets, hands, ring, rim, motors = LAB["apparatus"](
        level, width, tuple(range(6))
    )
    old_count = len(names)
    for u in rim:
        for v in mesh.near[u]:
            if v not in loc:
                assert v != mesh.sink
                loc.append(int(v))
                external = mesh.address(int(v))
                names.append(2 * int(external[0]) + external[1])
    index = {u: i for i, u in enumerate(loc)}
    chart = [
        [
            [index.get(int(v)) for v in row[u] if v >= 0]
            for row in (mesh.near, mesh.priority)
        ]
        for u in loc
    ]
    working = ring + rim
    beat = [m for m in motors for _ in range(3)]
    budget = {m: 84 for m in motors}
    for u, r in zip(rim, ring, strict=True):
        hands[u] = list(mesh.near[u]).index(r)
    origin = int(hands[rim[0]])

    def step(b, script):
        if script:
            assert SERVICE["mounted"](b, script) == 0

    def cut(b):
        return b.debit + b.credit

    def words(b, start):
        return {
            str(j): b.words(u)[start[u] :].tobytes().hex()
            for j, u in enumerate(loc)
            if b.debit[u] + b.credit[u] != start[u]
        }

    def clean(b):
        begin = cut(b)
        required = b.debit[working] + 42
        before = b.hand[working].copy()
        while np.any(b.debit[working] != required):
            choices = [
                u
                for u, end in zip(working, required, strict=True)
                if b.stock[u] > 1 and b.debit[u] < end
            ]
            assert choices
            step(b, choices)
        assert np.array_equal(before, b.hand[working])
        return words(b, begin)

    def refused(b):
        # mounted() checks eligibility before appending its first payment.
        before = cut(b)
        codes = [SERVICE["mounted"](b, [u]) for u in working]
        assert codes == [8] * 12 and np.array_equal(before, cut(b))
        return codes

    def reflections(b):
        answer = []
        for _ in range(5):
            start = cut(b)
            full = [u for u in rim if b.stock[u] > 1]
            assert len(full) <= 1
            step(b, full)
            while True:
                active = [u for u in ring if b.stock[u] > 1]
                if not active:
                    break
                assert len(active) == 1
                step(b, active)
            answer.append(words(b, start))
        return answer

    def trials(h, when, prefix, exchange, blank=False):
        hands[ring] = [(x + y) % 3 for x, y in zip(h, offsets, strict=True)]
        hands[rim[0]] = (origin - int(exchange)) % 3
        cold = S.Settlement(replace(mesh, hand=hands.copy())).advance()
        assert cold.settled and not (cold.credit + cold.debit).any()
        b = S.reserve(
            cold,
            {
                **budget,
                **({ring[0]: 1} if not blank else {}),
                **({rim[0]: 1} if exchange and not blank else {}),
            },
        )
        S.advance_reserved(b, budget, limit=0)
        after = 1 if when == "early" else 13
        step(b, beat * after)
        if not blank:
            S.advance_reserved(b, {ring[0]: 1}, limit=0)
        left = 28 - after
        while True:
            active = [u for u in ring if b.stock[u] > 1]
            if not active:
                break
            assert len(active) == 1 and left > 0
            step(b, beat + active)
            left -= 1
        step(b, beat * left)
        if prefix is not None:
            assert [b.words(u).tobytes().hex() for u in loc[:old_count]] == prefix
        purge = clean(b)
        assert list(b.stock[working]) == [1] * 6 + [1 + int(not blank)] + [1] * 5
        result = dict(cleanup=purge)
        if exchange and not blank:
            start = cut(b)
            step(b, [rim[0]])
            assert b.stock[rim[0]] == 1 and b.hand[rim[0]] == origin
            result["export"] = words(b, start)
            assert list(b.stock[working]) == [1] * 12
            result["refused"] = refused(b)
            result["parked"] = reflections(b)
            S.advance_reserved(b, {rim[0]: 1}, limit=0)
        if blank:
            result["refused"] = refused(b)
        result["returns"] = reflections(b)
        start = cut(b)
        assert all(b.stock[m] > 1 for m in motors)
        step(b, motors)
        result["close"] = words(b, start)
        assert not b.remaining
        return result

    selected = list(enroll(level))
    assert len(selected) == 89
    cases = []
    for j, h, when, prefix in selected:
        cases.append(
            dict(
                opening=j,
                launch=when,
                retained=trials(h, when, prefix, False),
                replacement=trials(h, when, prefix, True),
            )
        )
    blank = trials(selected[0][1], "early", None, False, blank=True)
    return dict(names=names, chart=chart, cases=cases, blank=blank)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a new archive.")
    for level in (1, 202):
        data = acquire(level, 4)
        if level == 202:
            assert data == acquire(level, 6)
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        path = HERE / f"level{level}.json.gz"
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert raw == gzip.decompress(path.read_bytes())
        print(
            f"Level {level}: both analyzers, actual outward transfer, replacement and blank checked.",
            flush=True,
        )
