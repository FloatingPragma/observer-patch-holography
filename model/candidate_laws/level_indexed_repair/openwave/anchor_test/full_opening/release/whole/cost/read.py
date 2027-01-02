"""Check separate work measurements against W's dated intervention responses."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
WHOLE = run_path(str(HERE.parent / "read.py"))
BASE, R, W = WHOLE["BASE"], WHOLE["R"], WHOLE["W"]
BIDS = tuple((25, b) for b in WHOLE["BIDS"])
REMOTE = ((30, 37), (37, 37))
RESTORED = ((30, 37, 37), (37, 37, 30))
PREPS = BIDS + REMOTE + RESTORED
JOBS = ((28, W), (2, 13), (6, 21), (30, 29))
DATES = (0, 25, 26, 27, 28, 29, 30)
SIZES = (96, 102)


DIGEST = "90c1e83d12821b8758ea60c60b7edea02ab0061351cce7c896efe8cd4e0307aa"


def job(doors, slots, initial, u, target, available, recorded):
    """All other workers wait. Check grants, requests and both sides of transfers."""
    words = [bytearray() for _ in range(38)]
    grants = []
    for i in range(3):
        need = int(not available)
        grants.append(need)
        available += need - 1
        d = (initial[u] + i) % 3
        v = doors[u][d]
        words[u].append(248 + d)
        if v != 38:
            words[v].append(251 + slots[v].index(u))
        if v == target:
            break
    assert not available and (v == target or target is None)
    assert recorded == [grants, [w.hex() for w in words]]
    return sum(grants)


def serial(doors, slots, start, donors, pages):
    _, expected, paths = BASE["run"](doors, slots, start, donors)
    assert pages == [R["pages"]([word]) for word in expected]
    return paths


def issues(books):
    return tuple(sum(x < 251 for x in bytes.fromhex(w)) for w in books)


def audit():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    words, rows = json.loads(raw)
    assert [(f, tuple(k)) for f, k, *_ in rows] == [
        (f, q) for f in (False, True) for q in PREPS
    ]
    doors, order, hand, _ = BASE["opening"]()
    near = {W}
    for _ in range(2):
        near.update(j for i in list(near) for j in order[i])
    assert near == {W, 22, 28, 13, 15, 21, 31}
    larger = set(near)
    for _ in range(2):
        larger.update(j for i in list(larger) for j in order[i])
    assert {30, 37}.isdisjoint(larger) and 29 in larger and 30 in order[29]
    arms, answers, paired, totals = {}, {}, {}, Counter()
    for flip, names, prep, jobs, routes, tests in rows:
        names = tuple(names)
        slots = [line[::-1] for line in order] if flip else order
        start, history, _ = BASE["run"](doors, slots, hand, names)
        assert prep == [R["pages"]([word]) for word in history]
        lane = history[-1][0]
        prices = tuple(
            job(doors, slots, start, u, target, 0, row)
            for (u, target), row in zip(JOBS, jobs, strict=True)
        )
        cost, a, b, far = prices
        via22, via28, triple = (
            serial(doors, slots, start, seq, batch)
            for seq, batch in zip(((22,), (28,), (W, W, W)), routes, strict=True)
        )
        x = cost - 1
        assert x in (0, 1)
        assert triple[0] == [W] + via22[0] and triple[1] == [W, 38]
        short = [28] + [15, 28] * x
        assert via28[0] == short + triple[0]
        assert triple[2] == [W] + short + [W, 22, W, 38]
        assert len(via28[0]) - len(via22[0]) == 2 * cost
        assert len(triple[2]) - 1 == 5 + 2 * x
        if names in BIDS:
            u, v = 2 - a, b - 2
            assert u in (0, 1) and v in (0, 1) and x == u * v
            forecast = (x, v, 1, 0, u * (1 - v), x)
        if names in REMOTE:
            assert prices[:3] == (2, 1, 3)
            arms[flip, names] = start, R["pages"](history), lane, jobs[:3], routes
        if names in RESTORED:
            assert far == 2
            assert paired.setdefault(flip, (start, lane, jobs, routes, tests)) == (
                start,
                lane,
                jobs,
                routes,
                tests,
            )
        assert len(tests) == len(SIZES) * len(DATES)
        it = iter(tests)
        for n in SIZES:
            signal = []
            for t in DATES:
                pos, local, indices = next(it)
                pages = [words[i] for i in indices]
                end, expected, cut, snapshots = R["service"](
                    start,
                    lane,
                    doors,
                    slots,
                    (n, n),
                    t,
                    3 if t else 0,
                    range(128) if t else (),
                )
                assert pages == expected
                counts = issues(pages)
                if not t:
                    assert pos is None and local is None and end == start
                    assert R["decode"](pages, slots, W) == (
                        (28, 22) * (n // 2),
                        (1,) * n,
                    )
                    assert sum(counts) == 70 * n
                    assert paired.setdefault(("W", flip, n), pages[W]) == pages[W]
                    base = pages
                    after = tuple(
                        sum(q)
                        for q in zip(
                            issues(pages), *(issues(z) for z in routes[2]), strict=True
                        )
                    )
                    continue
                # Independent replay stops immediately after W receives its t-th unit.
                state, purse, lengths = next(
                    row for row in snapshots if row[2][W] == cut
                )
                assert lengths == pos and purse[W] == 1
                assert all(purse[j] == 0 for j in (22, 28))
                assert job(doors, slots, state, W, None, purse[W], local) == 2
                assert counts == after
                w = bytes.fromhex(pages[W])
                assert pages[W][: 2 * cut] == base[W][: 2 * cut]
                assert sum(x >= 251 for x in w[:cut]) == t
                signal.append(WHOLE["grouped"](w, t + 2))
                if t == 29 and names in REMOTE:
                    active = tuple((j, state[j], purse[j]) for j in sorted(near))
                    before = tuple(pages[j][: 2 * pos[j]] for j in (W, 22, 28))
                    value = active, before, local, counts
                    key = flip, n
                    assert paired.setdefault(key, value) == value
                    assert signal[-1] == 3 - far and sum(counts) == 70 * n + 36
            word = tuple(signal)
            assert answers.setdefault(names, word) == word
            if names in BIDS:
                assert word == forecast
                totals[word] += 1
            elif names in REMOTE:
                assert word == (0, 0, 1, 0, 3 - far, 0)
            else:
                assert word == (1, 1, 1, 0, 0, 1)
    for flip in (False, True):
        first, second = [arms[flip, k] for k in REMOTE]
        assert first[2:] == second[2:]
        assert [i for i in range(38) if first[0][i] != second[0][i]] == [30]
        assert [i for i in range(38) if first[1][i] != second[1][i]] == [30, 37]
    assert answers[REMOTE[0]][4] == 1 and answers[REMOTE[1]][4] == 0
    assert totals == {
        (1, 1, 1, 0, 0, 1): 32,
        (0, 0, 1, 0, 0, 0): 8,
        (0, 1, 1, 0, 0, 0): 4,
        (0, 0, 1, 0, 1, 0): 4,
    }
    print("Original panel", totals)
    for name in REMOTE + RESTORED:
        print(name, answers[name])
    print(len(rows) * len(SIZES) * 6, "full turns at W, two grants each")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    audit()
