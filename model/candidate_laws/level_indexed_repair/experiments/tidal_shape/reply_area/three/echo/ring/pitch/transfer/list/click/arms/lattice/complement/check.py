"""Read the first 14 binary comparisons. Predict the following two-clock record."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
U = run_path(str(HERE / "closure.py"))
B = U["B"]
IDS, C, P = B["IDS"], B["C"], B["P"]
SHA = "8a423d7570a9fba767e335fca9397fcbfd68be9b24247d19a246ee9e45b54d09"


def z(s):
    return int(s in (1, 2))


def shift(u, i, j):
    return C["label"](u, (i,) + tuple(v for v in IDS if v != j))


def path(k, table):
    a = [table[k]]
    for pulse in B["PULSES"]:
        k = C["label"](k, pulse)
        a.append(table[k])
    return tuple(a)


def native(table):
    predicted = {k: path(k, table) for k in table}
    keys = {tuple(map(z, p[:27:2])): k for k, p in predicted.items()}
    assert len(keys) == 80 and len({s[:-1] for s in keys}) == 79
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == SHA
    samples = {}
    reps = B["openings"]()
    for pr, g, log, r in json.loads(raw):
        b = tuple(map(bytes.fromhex, r))
        assert P["triggers"](b, pr, B["PULSES"]) == log
        obs = B["readings"](b)
        # Hide the opening and all the intervening and future measurements.
        k = keys[tuple(map(z, obs[:27:2]))]
        assert predicted[k] == obs and (pr, k) not in samples
        samples[pr, k] = obs
        assert reps[k] == tuple(g)
    assert len(samples) == 160
    start = 26
    for pr in (False, True):
        rows = [samples[pr, k] for k in table]
        for j in range(100):
            assert Counter(a[j] for a in rows) == {0: 12, 1: 21, 2: 21, 3: 26}
        triple = [
            sum(
                tuple(map(z, a[j : j + 3])) == (1, 0, 1)
                for a in rows
                for j in range(start + p, 98, 2)
            )
            for p in (0, 1)
        ]
        assert triple == [320, 312]
        print("Priority", pr, "held pairs", 80 * 73, "101 counts", triple)
        # Compare the complete-step transition frequencies to the held forecast.
        rows0 = Counter((a[j], a[j + 2]) for a in rows for j in range(start, 98, 2))
        assert rows0 == Counter(
            (table[k], table[shift(k, i, j)]) for k in table for i, j in B["TEST"]
        )


def transfer(table):
    steps = B["TEST"]
    counts = {k: Counter(shift(k, i, j) for i, j in steps) for k in table}
    assert all(len(v) == 27 for v in counts.values())
    for k in table:
        for v in table:
            assert counts[k][v] == counts[v][k]
        assert sum(counts[k].values()) == 36
    seen = {(0, 0)}
    while True:
        after = seen.union(*(set(counts[k]) for k in seen))
        if seen == after:
            break
        seen = after
    assert len(seen) == 80
    # Frequency of unequal periods. The two-step command table is measured.
    assert sum(z(p) for p in table.values()) == 42
    initial = {k: 40 * z(p) - 21 for k, p in table.items()}

    def moments(allowed):
        a = initial
        m = []
        for n in range(4):
            m.append(sum(a[k] * initial[k] for k in table))
            a = {k: sum(a[shift(k, i, j)] for i, j in allowed) for k in table}
        return [F(t, m[0] * len(allowed) ** n) for n, t in enumerate(m)]

    _, r, s, t = moments(steps)
    assert (r, s, t) == (F(391, 3591), F(649, 32319), F(827, 166212))
    assert s > r * r and s != 2 * r * r - 1 and r * t > s * s
    # Count the identical net allocation only once instead of six times.
    thinner = [(i, j) for i, j in steps if i != j or i == IDS[0]]
    assert len(thinner) == 31 and moments(thinner)[1] == -F(431, 12369)
    print("Independent full steps", r, s, t, "merged holds", moments(thinner)[1])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    table = U["prove"]()
    native(table)
    transfer(table)
