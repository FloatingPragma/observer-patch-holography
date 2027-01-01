"""Which trips reach 0, when they clear, and which replies miss the next issue."""

from collections import Counter
from hashlib import sha256
import gzip
from itertools import combinations
import json
import sys
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
E = run_path(str(HERE / "entries.py"))
REGION, CORE, DOORS = (E[k] for k in ("REGION", "CORE", "DOORS"))


def controls():
    for reverse in False, True:
        for seed in 404, 2262:
            yield seed, reverse, "bare", E["START"] + CORE


def delayed(window):
    return window[-1] == 33 and (window[-2] == 65 or window[-7] == 33)


def calibrate(sites):
    before = []
    after = []
    for tour in E["cycles"](sites):
        past = []
        hub = []
        for i, q in enumerate(6 * tour):
            _, route, reply = E["move"](q, sites)
            late = reply and len(route) > 5
            record = i >= 5 * len(tour)
            if record:
                assert ((7, 2) in route) == (past[-2:] == [True, False])
                before.append((tuple(past), reply, late))
            past.append(reply)
            for j, (v, k) in enumerate(route):
                if v == 0:
                    hub.append(route[j - 1][0])
                    if record and k == 1:
                        assert reply and delayed(hub) == late
                        after.append((tuple(hub), late))
    return before, after


def tables():
    full, h = calibrate(REGION)
    bare, k = calibrate(CORE)
    for examples, depth in ((full, 58), (bare, 17), (full + bare, 66)):
        maps = {w[-depth:]: (r, lag) for w, r, lag in examples}
        assert all(maps[w[-depth:]] == (r, lag) for w, r, lag in examples)
        for col in (1, 2):
            assert len({(x[0][1 - depth :], x[col]) for x in examples}) > len(
                {x[0][1 - depth :] for x in examples}
            )
    for records, n in ((h, 7), (k, 2), (h + k, 7)):
        assert len({(w[1 - n :], lag) for w, lag in records}) > len(
            {w[1 - n :] for w, lag in records}
        )
        assert len({(w[-n:], lag) for w, lag in records}) == len(
            {w[-n:] for w, lag in records}
        )
    for i, j in combinations(range(-7, 0), 2):
        assert len({(w[i], w[j], lag) for w, lag in h + k}) > len(
            {(w[i], w[j]) for w, lag in h + k}
        )
    return maps


def source(word, heard, look):
    launches = [j for j, v in enumerate(word) if v == 9]
    bits = []
    rows = []
    for lo, hi in zip(launches, launches[1:] + [len(word)], strict=True):
        hit = bits[-2:] == [True, False]
        prediction = look[tuple(bits[-66:])] if len(bits) >= 74 else None
        segment = word[lo + 1 : hi]
        assert segment.count(heard) <= 1
        reply = heard in segment
        late = reply and 10 in segment[: segment.index(heard)]
        if prediction is not None:
            assert prediction[0] == reply
            if hi < len(word):
                assert prediction[1] == late
        rows.append((hit, reply, late))
        bits.append(reply)
    return rows


def center(word, peers):
    """One cluster per receipt from 7. Only 0's book enters."""
    dates = []
    flags = {}
    history = []
    for i, (r, d) in enumerate(zip(word[::2], word[1::2], strict=True)):
        history.append(peers[r - 11])
        if history[-1] == 7:
            dates.append(i)
        if i >= 30 and d == 9:
            flags[i] = delayed(history)
    blocks = [(1, 0) if word[2 * j - 1] == 9 else (0, 1, 0) for j in dates[1:]]
    return dates, blocks, flags


def verify(row, case, look, total):
    bare = case[2] == "bare"
    words, peers = E["replay"](row, case)
    readings = source(words[2], 11 + peers[2].index(7), look)
    dates, blocks, flags = center(words[0], peers[0])
    sites = CORE if bare else REGION
    place = Counter()
    actual = []
    checked = 0
    for i, (hit, reply, late) in enumerate(readings):
        prev, u = 2, 7
        reached = False
        length = 0
        while u in sites:
            length += 1
            j = place[u]
            r, d = words[u][j : j + 2]
            place[u] += 2
            assert r == 11 + peers[u].index(prev) and 8 <= d <= 10
            if u == 0:
                if prev == 7:
                    assert not reached and dates[len(actual)] == j // 2
                    actual.append(i)
                    reached = True
                if d == 9 and j // 2 in flags:
                    assert reply
                    if i + 1 < len(readings):
                        assert flags[j // 2] == late
                        total["0 predictions", late] += 1
                    checked += 1
            prev, u = u, DOORS[u][d - 8]
        assert reply == (u == 2)
        if i >= 2:
            assert hit == reached
            total["2 hit test", hit] += 1
        if i >= 74 and i + 1 < len(readings):
            total["2 future", late] += 1
        if reply:
            if i + 1 < len(readings):
                assert late == (length > 5)
                total["reply", length] += 1
            elif length == 7:
                total["last seven", late] += 1
        if i + 1 < len(readings):
            total["next launch", reply] += 1
    assert len(actual) == len(dates) and checked == len(flags)
    assert all(place[u] == len(words[u]) for u in sites)
    answers = tuple(int(r) for h, r, lag in readings)
    for block, i, j in zip(blocks, actual[:-1], actual[1:], strict=True):
        assert block == answers[i:j]
        total["block", block] += 1
    return words, peers, (len(readings), length, reply, late)


def terminal(look):
    extra = gzip.decompress((HERE / "last.json.gz").read_bytes())
    assert (
        sha256(extra).hexdigest()
        == "4925f2d53205508b1ea439621bee0e772e292b7df2c4c0ce02e9a92bcd312b52"
    )
    if sys.argv[1:] == ["--acquire"]:
        assert E["acquire"]() == gzip.decompress(E["OUT"].read_bytes())
        assert E["acquire"](controls()) == extra
    else:
        assert not sys.argv[1:]
    for row, case in zip(json.loads(extra), controls(), strict=True):
        words, ranks, reading = verify(row, case, look, Counter())
        assert reading == (604, 7, True, case[0] == 404)
        assert row[5] == [2, 2 if case[0] == 404 else 1, 1, 2, 1, 1, 2]
        v = words[2]
        assert v.rfind(b"\x09") == 3619
        a, b = (11 + ranks[2].index(u) for u in (25, 7))
        if case[0] == 404:
            assert v[3620:] == bytes((a, 10, b, 8))
            first = words
        else:
            assert v[3620:] == bytes((b, 10))
            assert first[2][:3620] == v[:3620]
            assert all(first[u] == words[u] for u in CORE)
            assert first[25][1] != words[25][1]


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    data = gzip.decompress(E["OUT"].read_bytes())
    assert sha256(data).hexdigest() == E["DIGEST"]
    look = tables()
    total = Counter()
    for row, case in zip(json.loads(data), E["cases"](), strict=True):
        if case[2] != "short":
            verify(row, case, look, total)
    assert total == {
        ("2 future", False): 6174,
        ("2 future", True): 170,
        ("next launch", False): 4414,
        ("next launch", True): 2818,
        ("2 hit test", False): 4408,
        ("2 hit test", True): 2812,
        ("block", (1, 0)): 1214,
        ("block", (0, 1, 0)): 1594,
        ("0 predictions", False): 922,
        ("0 predictions", True): 174,
        ("reply", 1): 1602,
        ("reply", 3): 790,
        ("reply", 5): 236,
        ("reply", 7): 166,
        ("reply", 9): 24,
        ("last seven", False): 2,
    }
    print("7220 launch marks, 2808 blocks, 6344 predictions at 2 and 1096 at 0")
    terminal(look)
    print(
        "404 and 2262 agree through 3620 at 2, opposite return order in both priorities"
    )


if __name__ == "__main__":
    main()
