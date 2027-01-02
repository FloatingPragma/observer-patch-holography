"""Predict U's passive continuation from C's own book and V's delivered mark."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE / "mix.py"))
BASE = OLD["OLD"]
LAB = run_path(
    str(
        HERE.parents[1]
        / "experiments/collective_current/phase_transport/half_rate/independent_time"
        / "passive.py"
    )
)


def load(name, digest):
    raw = decompress((HERE / name).read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def mark(word, symbol, k):
    """Position of a local entry, counting from 1."""
    assert k > 0
    end = 0
    for _ in range(k):
        end = word.index(symbol, end) + 1
    return end


def decode(chart, labels, books):
    names = dict(zip(labels[:7], "UCBHVDW", strict=True))
    result = {}
    for i, (label, role) in enumerate(names.items()):
        out, inc = chart[label]
        symbols = [names.get(z, "E").lower() for z in out] + [
            names.get(z, "E") for z in inc
        ]
        result[role] = "".join(symbols[v] for v in bytes.fromhex(books[i]))
    return result


def compare(words, k):
    h, c, b, w = (words[n] for n in "HCBW")
    # H's first issue announces the offset. No lookahead to a future b.
    offset = next(v for v in h if v.islower()) != "b"
    j = k - int(offset)
    offer_h, offer_c = mark(h, "b", j), mark(c, "w", k)
    h, c = h[:offer_h], c[:offer_c]
    vy, send_v = mark(h, "V", j), mark(h, "v", k - 1)
    bx, send_b = mark(c, "B", k), mark(c, "b", k)
    assert max(vy, send_v) < offer_h and max(bx, send_b) < offer_c
    y, x = int(vy < send_v), int(send_b < bx)
    assert h[-2].islower() == y and c[-2].isupper() == x
    r, s = mark(b, "H", j), mark(w, "C", k)
    issue_b, issue_w = mark(b, "c", k), mark(w, "e", k)
    assert r < issue_b and issue_w < s
    assert x == b[:issue_b].count("C") + 1 - k
    assert y == k - w[:issue_w].count("D")
    origin = words["V"]
    stamp = sum(map(str.isupper, origin[: mark(origin, "h", j)]))
    return x, y, r, s, h, c, stamp


def current(book, clocks, k):
    """Read only through C's kth receipt from B. No program or opening label."""
    end = mark(book, "B", k)
    head = book[:end]
    i = sum(map(str.isupper, head))
    return int(head.count("b") >= k), clocks[i - 1]


def forecast(book, clocks, k):
    a, _ = current(book, clocks, 2)
    delta = 1 - a
    x, m = current(book, clocks, k)
    y = 3 * k - 3 + delta - m
    assert y in (0, 1)
    return x, y


def check():
    old = load("orders.json.gz", BASE["DIGEST"])
    mix = load("mix.json.gz", OLD["DIGEST"])
    clock = load(
        "marks.json.gz",
        "075009d23a03350c6714f07ecfdb7c5ac1eb7e369e1e875f3c50cd11dfe3f31c",
    )
    stats, gaps, changes = Counter(), Counter(), Counter()
    assert set(old) == set(mix) == set(clock)
    for key, (labels, cases) in old.items():
        level, _, reverse = map(int, key.split("/"))
        chart, at = LAB["layout"](level, reverse)
        assert set(clock[key]) == set(cases)
        for idx, (_, runs) in cases.items():
            quartet = {}
            assert set(clock[key][idx]) == set(runs) | set(mix[key][idx][1])
            for series, table in (("initial", runs), ("extended", mix[key][idx][1])):
                for program, (cuts, records, _) in table.items():
                    words = decode(chart, labels, records)
                    c = words["C"]
                    clocks = clock[key][idx][program]
                    assert len(clocks) == sum(map(str.isupper, c))
                    assert clocks == sorted(clocks)
                    bits = BASE["OPENING"][int(idx)]
                    for k, op in enumerate(program, 2):
                        end = mark(c, "B", k)
                        n = sum(map(str.isupper, c[:end]))
                        x, y = forecast(c[:end], clocks[:n], k)
                        assert bits == (x, y)
                        assert (
                            current(c, clocks, k)[1]
                            == 3 * k - 3 + (idx in ("3", "54")) - y
                        )
                        a, b, r, s, h, t, stamp = compare(words, k)
                        assert clocks[n - 1] == stamp
                        assert (a, b) == bits
                        # Before either controller can receive an extra permission.
                        before, after = cuts[5 * k - 3 : 5 * k - 1]
                        assert (
                            cuts[5 * k - 5][1] < end <= cuts[5 * k - 4][1] < before[1]
                        )
                        bits = OLD["image"]((x, y), op)
                        stats[series] += 1
                        if k > 2:
                            changes[
                                current(c, clocks, k)[1] - current(c, clocks, k - 1)[1]
                            ] += 1
                        if op != "G":
                            continue
                        assert r <= before[2] and s <= before[6]
                        assert (after[2] - before[2], after[6] - before[6]) == (
                            x == y,
                            x,
                        )
                        stats["G"] += 1
                        gaps[before[2] - r, before[6] - s] += 1
                        if k == 3 and program in ("FG", "TG", "JG", "LG"):
                            left = tuple(
                                words[z][: before[i]] for i, z in enumerate("UCB")
                            )
                            right = tuple(
                                words[z][: before[i]] for i, z in enumerate("HVDW", 3)
                            )
                            quartet[x, y] = (
                                left,
                                right,
                                h,
                                t,
                                clocks[: n - 1],
                                clocks[n - 1],
                            )
                    # Now read U independently, at the prescribed later marks.
                    answers = BASE["analyze"](
                        bytes.fromhex(records[0]),
                        chart[labels[0]][1],
                        labels[1],
                        at[2045],
                        at[1941],
                        len(program) + 2,
                    )
                    assert answers == (1 - bits[0], 1 - bits[1])[: len(answers)]
                    stats["answers"] += len(answers)
                    stats["arms"] += 1
            if idx not in ("1", "3"):
                continue
            assert len(quartet) == 4
            stats["quartets"] += 1
            for (x, y), (left, right, h, c, earlier, last) in quartet.items():
                for (u, v), (a, b, t, j, prior, new) in quartet.items():
                    assert (left == a) == (x == u) and (right == b) == (y == v)
                    if x == u and y != v:
                        assert sum(map(str.isupper, h)) == sum(map(str.isupper, t))
                        assert earlier == prior and last - new == v - y
                        assert len(h) == len(t) and h[-2].isupper() != t[-2].isupper()
                    if y == v and x != u:
                        assert sum(map(str.isupper, c)) == sum(map(str.isupper, j))
                        assert len(c) == len(j) and c[-2].isupper() != j[-2].isupper()
    assert stats == {
        "initial": 648,
        "extended": 1200,
        "G": 432,
        "quartets": 12,
        "answers": 1776,
        "arms": 912,
    }
    assert changes == {2: 234, 3: 468, 4: 234}
    assert gaps == {
        (2, 0): 18,
        (2, 1): 18,
        (3, 0): 198,
        (3, 1): 54,
        (4, 0): 108,
        (4, 1): 36,
    }
    return stats, gaps, changes


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(check())
