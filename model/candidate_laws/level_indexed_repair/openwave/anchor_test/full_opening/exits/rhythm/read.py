"""Read the two detector rhythms without elapsed dates or clock-mark payloads."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
X = run_path(str(HERE.parent / "read.py"))
D = X["DOORS"]
V = range(38)
PAIRS = {1744: (34, 37), 519: (33, 34)}
SETS = ("", "A", "B", "AB", "BA", "AA", "BB")
TABLE = {
    1: ("DDS", "DDS", "SSS", "SSS", "SSS"),
    2: ("DSS", "DDS", "DDS", "SDS", "SDS"),
    3: ("DDS",) * 5,
}


def archive():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "3a99674ef82211d35bf43361b2188d6b3d6f82c2ef5852ffbd2d7f6767999ee8"
    )
    return json.loads(raw)


def replay(slots, hand, lane, n, planned, logged, page):
    extra = [0] * 38
    extra[1] = 6 * n
    cut = {}
    nextdoor = hand.copy()
    receipts = [0] * 38
    out = [bytearray() for _ in V]
    while any(extra):
        incoming = {}
        for u in range(lane, 38, 2):
            for _ in range(min(3, extra[u])):
                extra[u] -= 1
                d = nextdoor[u]
                nextdoor[u] = (d + 1) % 3
                out[u].append(248 + d)
                v = D[u][d]
                if v != 38:
                    incoming.setdefault(v, set()).add(u)
        lane ^= 1
        for v, w in incoming.items():
            for j, u in enumerate(slots[v]):
                if u in w:
                    out[v].append(251 + j)
                    receipts[v] += 1
                    extra[v] += 1
        for v, t in planned.items():
            if str(v) not in cut and receipts[v] >= t:
                cut[str(v)] = [receipts[v], len(out[v]), len(out[32]), len(out[33])]
                extra[v] += 6 * n if v == 0 else 1
    assert len(cut) == len(planned) and logged == cut
    assert page == {str(v): out[v].hex() for v in V if out[v]}
    return nextdoor, lane


def signs(page, v):
    return "".join("+" if op >= 251 else "-" for op in bytes.fromhex(page[str(v)]))


def window(page, v, offset):
    word = signs(page, v)[offset : offset + 48]
    assert len(word) == 48
    code = "".join(
        {"++--": "D", "+-+-": "S"}.get(word[j : j + 4], "?") for j in range(0, 48, 4)
    )
    if "?" in code or code != 4 * code[:3]:
        return None
    period = next(d for d in range(1, 13) if word[d:] == word[:-d])
    assert period == {"SSS": 2, "DDD": 4}.get(code[:3], 12)
    return code[:3]


def amplitude(code):
    # In the basis (1,w) for w^2+w+1=0. Strip the same nonzero
    # factor for the four-posting template from every fundamental.
    a, b, c = map(int, (t == "D" for t in code))
    return a - c, b - c


def cost(hand, slots):
    def hits(prep):
        *_, routes = X["RUN"](D, slots, hand, prep + [26])
        return min(routes[-1].count(v) for v in (13, 16)) >= 3

    if hits([]):
        return 0, []
    bids = [u for u in V if hits([u])]
    if bids:
        return 1, bids
    assert hits([34, 37])
    return 2, []


def prices(h, s):
    result = {}
    for name in SETS:
        hand, _, _ = X["RUN"](D, s, h, [34 if c == "A" else 37 for c in name])
        result[name] = cost(hand, s)
    assert [result[name][0] for name in SETS] == [2, 1, 1, 0, 0, 1, 1]
    assert result["AA"][1] == [14, 23, 29, 30, 34, 37] and result["BB"][1] == [30]
    return {name: 2 - v[0] for name, v in result.items()}


def expected(seed):
    for n, k, prep in product((16, 23, 41) if seed == 1744 else (23,), (1, 2, 3), SETS):
        yield n, k, prep, 0, 0
    if seed == 1744:
        for x, y in product((0, 7, 19, 43), repeat=2):
            if x or y:
                yield 41, 2, "", x, y


def check():
    survey = run_path(str(HERE.parent / "switch/read.py"))["load"]("../two")
    summary = Counter()
    controls = Counter()
    results = {}
    for (seed, flip, cold, rows), case in zip(
        archive(), product(PAIRS, (False, True)), strict=True
    ):
        assert (seed, flip) == case
        s, h0, l0 = X["initial"](seed, flip, cold)
        old, before, _, tests = survey[seed - 384]
        assert old == seed
        if not flip:
            assert before == cold
        earlier = {tuple(p): q for p, _, (q,) in tests}
        pair = PAIRS[seed]
        if seed == 1744:
            saving = prices(h0, s)
        for ((n, k, prep, (x, y)), (setup, log, pages, probe)), target in zip(
            rows, expected(seed), strict=True
        ):
            assert target == (n, k, prep, x, y)
            pending = {v: t for v, t in zip(pair, [x, y]) if t}
            program = [pair["AB".index(a)] for a in prep]
            h, now = h0, l0
            for v, test in zip(program, setup, strict=True):
                h, now, issued = X["replay"](h, s, [v], now)
                assert issued == test
            end, lane = replay(s, h, now, n, {0: k, **pending}, log, pages)
            prepared = program + list(pending)
            ref = X["RUN"](D, s, h0, prepared)[0]
            assert end == ref
            assert X["replay"](end, s, [26], lane)[2] == probe
            if not flip:
                assert probe == earlier[tuple(prepared)]
            else:
                assert probe == X["RUN"](D, s, ref, [26])[1][0][1]
                # No ties along a single-surplus flight.
                assert (
                    X["RUN"](D, X["SLOTS"], ref, [26])[1][0][1]
                    == earlier[tuple(prepared)]
                )
            issues = sum(
                x < 251 for word in pages.values() for x in bytes.fromhex(word)
            )
            assert issues == 420 * n + len(pending)
            assert log["0"][0] == k
            assert all(len(signs(pages, v)) == 12 * n for v in (32, 33))
            offsets = [12 * (n - 8)] if pending else [96, 12 * (n - 8)]
            assert all(max(p[2:]) <= min(offsets) for p in log.values())
            effective = (
                prep if not pending else "".join(a for a, j in zip("AB", (x, y)) if j)
            )
            idx = SETS.index(effective)
            observed = [(window(pages, 32, i), window(pages, 33, i)) for i in offsets]
            results[seed, flip, target] = observed
            summary["unchanged"] += 1
            if seed == 519:
                if idx < 5:
                    for i, (a, b) in enumerate(observed):
                        controls[
                            k, i, a == TABLE[k][idx] and (k != 2 or b == "DDS")
                        ] += 1
                continue
            if pending:
                assert k == 2 and n == 41
                summary["delayed"] += 1
                summary["threshold overshoot"] += any(
                    log[str(v)][0] != t for v, t in pending.items()
                )
            elif idx < 5:
                summary["original"] += 1
            else:
                summary["duplicates"] += 1
            for a, b in observed:
                if idx < 5:
                    assert a == TABLE[k][idx], (target, observed)
                if k != 2:
                    continue
                assert b == ("SDS" if effective == "BB" else "DDS")
                assert a == ("DSS", "DDS", "SDS")[saving[effective]]
                assert amplitude(a) == ((1, 0), (1, 1), (0, 1))[saving[effective]]
                if idx < 5:
                    assert [op for op in bytes.fromhex(pages["0"])[:3]] == [
                        251 + s[0].index(11),
                        248,
                        251 + s[0].index(5),
                    ]
            if k == 2:
                summary["priced"] += 1
    print(dict(summary), "519 matches by setting and window", dict(controls))
    assert summary["unchanged"] == 198 and summary["delayed"] == 30
    assert summary == {
        "unchanged": 198,
        "original": 90,
        "duplicates": 36,
        "priced": 72,
        "delayed": 30,
        "threshold overshoot": 16,
    }
    for i in (0, 1):
        assert controls[1, i, True] == 4 and controls[1, i, False] == 6
        assert controls[2, i, False] == controls[3, i, False] == 10
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
