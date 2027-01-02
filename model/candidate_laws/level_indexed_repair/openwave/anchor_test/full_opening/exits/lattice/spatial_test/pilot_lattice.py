"""Squared payments and the reflected form on seven pilot gaps at 11."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "pilot.py"))


def measured(slots, pages):
    # Membership of an intake uses the issue count, ignoring receipt priority.
    pilots, auxiliary = [], Counter()
    n = 0
    for x in bytes.fromhex(pages["11"]):
        if x < 251:
            n += 1
        elif slots[11][x - 251] == 0:
            pilots.append(n)
        else:
            source = slots[11][x - 251]
            assert source in (14, 18)
            auxiliary[n, source] += 1
    a, b = [[auxiliary[t, u] for t in pilots[105:133]] for u in (14, 18)]
    assert len(a) == len(b) == 28 and set(a + b) <= {0, 1}
    assert all(pilots[106 + i] - pilots[105 + i] == 1 + a[i] + b[i] for i in range(28))
    return [(x + y) ** 2 for x, y in zip(a, b, strict=True)]


def product(q, lag):
    return sum(q[t] * q[t + lag] for t in range(7))


def test(q):
    first = q[:7]
    assert q == first * 4
    assert 4 in first and min(first) <= 1
    # Forecast every lag up to 21 using only the first seven measurements.
    expected = [product(first * 2, j) for j in range(7)]
    d = [product(q, j) for j in range(22)]
    assert d == [expected[j % 7] for j in range(22)]
    for stride in (1, 2):
        witness = d[7 - stride] + d[7 + stride] - 2 * d[7]
        assert witness == -sum((q[i] - q[i + stride]) ** 2 for i in range(7))
        assert witness <= -18
    reversed_word = any(q[i : i + 7] == first[::-1] for i in range(7))
    return reversed_word, 7 * d[2] < sum(first) ** 2


def report(readings, size, reversible, negative):
    pairs = [test(q) for q in readings]
    totals = (len(pairs), sum(a for a, b in pairs), sum(b for a, b in pairs))
    assert totals == (size, reversible, negative)
    print("Trials, reversal symmetric, negative centred second lag", totals)


def native():
    raw = decompress((HERE / "pilot.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == P["RAW"]
    for (flip, cold, panel), expected in zip(
        json.loads(raw), (False, True), strict=True
    ):
        assert flip == expected
        slots, _, _ = P["P"]["X"]["initial"](1744, flip, cold)
        readings = {}
        for (p, changed, _, _, pages), job in zip(panel, P["jobs"](), strict=True):
            assert (tuple(p), changed) == job
            readings[job] = measured(slots, pages)
        report((readings[p, False] for p in P["NEW"]), 76, 66, 25)
        for p, a, b in [((), 22, 27), ((2, 10), 36, 18)]:
            ref, control = readings[p, False], readings[p, True]
            test(ref)
            assert ref[:7] == control[:7]
            assert product(control, 0) == product(ref, 21) == a
            assert product(control, 21) == b
            print("Priority reversed", flip, p, "lag 21 before and after", a, b)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    native()
    seed = P["originals"]()
    report(
        (
            measured(seed[0], P["replay"](seed, p))
            for k in range(3)
            for p in combinations_with_replacement(range(38), k)
        ),
        780,
        598,
        381,
    )
