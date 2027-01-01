"""Enumerate local funding stops for a late choice at 8 or 10."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LOCAL = (
    HERE.parents[2]
    / "experiments/particle_identification/joint/field_probe_x/reversible_command"
    / "continuation/lattice/same_clock/peer/choice/trine/quarter/four/stream/local"
)
OPS = run_path(str(LOCAL / "acquire.py"))
RESERVE = OPS["reserve"]
ADMIT = OPS["advance_reserved"]


def fund(bank, site, n, reverse):
    b = RESERVE(bank, {site: n})
    ADMIT(b, {site: n}, reverse=reverse)
    assert b.settled
    return b


def size(b):
    return int(b.credit[0] + b.debit[0])


def local(b):
    assert b.a.bea == 5 and not b.mask[0] and not any(b.page[0]) and not any(b.ack)
    return (
        b.words(0).tobytes(),
        b.front[0, : b.credit[0]].astype("<i8").tobytes(),
        b.first.tolist(),
        b.direct.tolist(),
        b.known[0].tolist(),
        [[n, list(v)] for (u, n), v in b.funding_log.items() if u == 0],
    )


def menu(base, reverse, path=()):
    """Branch after each half-visit giving a legal new funding version.

    An edge stores the local version, extra half-visits with no local entry
    since that version was reached, and the amount added at 0.
    """
    spent = sum(n for _, _, n in path)
    if not path:
        stops = [(0, 0)]
    else:
        stops = []
        b = RESERVE(base, {0: spent})
        for cut, delay, n in path:
            while size(b) - size(base) < cut:
                assert not b.settled
                b.advance(limit=1, reverse=reverse)
            for _ in range(delay):
                assert not b.settled
                b.advance(limit=1, reverse=reverse)
            assert size(b) - size(base) == cut
            if cut in (2, 3):
                assert b.credit[0] - base.credit[0] == cut - 2
            ADMIT(b, {0: n}, limit=0, reverse=reverse)
            assert b.funding_log[0, size(base) + cut] == (n,)
        delay = 0
        while not b.settled:
            prev = size(b)
            b.advance(limit=1, reverse=reverse)
            delay = delay + 1 if prev == size(b) else 0
            if size(b) - size(base) > path[-1][0]:
                stops.append((size(b) - size(base), delay))
        yield path, b
    for cut, delay in stops:
        for n in range(1, 4 - spent):
            yield from menu(base, reverse, (*path, (cut, delay, n)))


def cases(row, reverse):
    k, rev = row["key"], row["reverse"]
    ids, opening = OPS["setup"](202, rev, 1478)
    parent, _ = OPS["release"](opening, ids, OPS["PULSES"][k], reverse)
    warm = fund(parent, 0, {"B": 4, "C": 10}[k], reverse)
    start = size(warm)
    old = row["before"]
    w, marks, *rest = local(warm)
    assert start == old["entries"] and warm.credit[0] == old["receipts"]
    assert sha256(w).hexdigest() == old["word"]
    assert sha256(marks).hexdigest() == old["marks"]
    assert rest == [old[key] for key in ("first", "direct", "known", "grants")]
    assert warm.a.near[0].tolist() == [3, 5, 7]
    assert warm.a.priority[0].tolist() == [3, 5, 7][:: -1 if rev else 1]

    answers = {}
    for site in (8, 10):
        base = fund(warm, site, 1, reverse)
        assert local(base) == local(warm)
        detour = (k == "B") == (site == 8)
        results = {}
        for path, b in menu(base, reverse):
            sched = tuple((j, n) for j, _, n in path)
            delays = tuple(d for _, d, _ in path)
            batches = tuple(n for _, n in sched)
            cut = sched[-1][0]
            cost = sum(batches)
            word = tuple(b.words(0)[start:].tolist())
            new_marks = b.front[0, base.credit[0] : b.credit[0]].tolist()
            via3 = 5 if rev else 3
            early = batches in ((2, 1), (1, 1, 1)) and cut == 2
            together = batches in ((3,), (1, 2))
            if cost == 1:
                target = (2,)
            elif cost == 2:
                target = (2, 0, via3, 1, 4, 2)
            elif together and detour:
                target = (2, 0, 1, 4, 2, via3, 0)
            elif (together and not detour) or (early and detour and delays[-1] < 2):
                target = (2, 0, 1, *sorted((4, via3)), 2, 0)
            elif cut in (2, 3):
                target = (2, 0, via3, 1, 2, 4, 0)
            else:
                target = (2, 0, via3, 1, 4, 2, 0)
            assert word == target
            if cost == 3:
                assert Counter(word) == Counter((2, 0, 1, 4, via3, 2, 0))
            lo = 17270 if k == "B" else 17273
            assert new_marks == (
                []
                if cost == 1
                else [lo + 3 * (word.index(4) < word.index(via3)), lo + 3]
            )
            values = results.setdefault(sched, {})
            assert delays not in values
            values[delays] = local(b)
        answers[site] = results

    always = {((0, n),) for n in (1, 2, 3)} | {((0, 1), (1, n)) for n in (1, 2)}
    split = {((0, 2),), ((0, 1), (1, 1))}
    expected = always | {(*p, (j, 1)) for p in split for j in range(2, 7)}
    assert answers[8].keys() == answers[10].keys() == expected
    robust = {((0, 3),), ((0, 1), (1, 2))}
    fast = {(*p, (2, 1)) for p in split}
    visits = 0
    for sched in expected:
        a, b = answers[8][sched], answers[10][sched]
        visits += len(a) + len(b)
        zeros = (0,) * len(sched)
        assert (a[zeros] != b[zeros]) == (sched in robust | fast)
        assert all(x != y for x in a.values() for y in b.values()) == (sched in robust)
        if sched in fast:
            det, direct = (a, b) if k == "B" else (b, a)
            assert {d[-1] for d in det} == {0, 1, 2}
            assert {d[-1] for d in direct} == {0}
            for d, report in det.items():
                assert report == (det[zeros] if d[-1] < 2 else direct[zeros])
        else:
            assert all(r == a[zeros] for r in a.values())
            assert all(r == b[zeros] for r in b.values())
    return visits


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    archive = json.loads(decompress((LOCAL / "late/late.json.gz").read_bytes()))
    rows = {(r["key"], r["reverse"]): r for r in archive}
    for key, rev, reverse in product(("B", "C"), (False, True), (False, True)):
        n = cases(rows[key, rev], reverse)
        print(key, rev, reverse, n, "runs, 15 schedules, 4 immediate and 2 robust")
