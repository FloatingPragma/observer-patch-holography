"""Reconstruct three mode phases and compare the fitted beam in three frames."""

from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def phase(word, cutoff):
    # Number of receipts before each send. 0 goes to 23 and 2 to 3.
    clock = 0
    trains = {0: [], 2: []}
    for op in word:
        if op >= 3:
            clock += 1
            if clock == cutoff:
                break
        elif op in trains:
            trains[op].append(clock)
    assert clock == cutoff
    left, right = [trains[d][-5:] for d in (0, 2)]
    for dates in left, right:
        assert len(dates) == 5 and all(y - x == 3 for x, y in zip(dates, dates[1:]))
    # One cycle at unit norm. The phase exponents are mod 3.
    gap = (right[-1] - left[-1]) % 3
    return tuple(j * gap % 3 for j in range(3))


def projection(exponents):
    # Squared norm of the inner product with the gap-one mode.
    # Real parts of the three cube roots are 1, -1/2, -1/2.
    return Q(
        sum(
            (2, -1, -1)[(x - i - y + j) % 3]
            for i, x in enumerate(exponents)
            for j, y in enumerate(exponents)
        ),
        18,
    )


def detect(row, links, first, prefix):
    pr, s, a, c, n, bits, log, raw, u, v, bills = row
    b = tuple(map(bytes.fromhex, raw))
    mode = phase(b[5], 54 + 3 * s)
    prob = projection(mode)
    assert prob in (0, 1) and prob == 1 - (a ^ c)
    # First pulse only. Count the sponsor's returns and the actual sender.
    k = 42 + 2 * s
    marker = u[0][k - 1] - (k - 2)
    assert marker == int(bits[0]) * prob
    at, sender, issue = links(pr, b)[0][k - 1]
    assert sender == 1 and b[1][issue] == 0
    assert (at - k + 1) == 3 * (82 + 4 * s)
    # Independently read the answer at 23, before the return to 19.
    witness(b, path=links(pr, b), first=first, threshold=117 + 6 * s, k=k, z=marker)
    # Test the local source reading before using the report at 19.
    cut = [j for j, q in enumerate(b[5]) if q >= 3][53 + 3 * s]
    depart = b[5].index(2, cut + 1)
    path = links(pr, b)
    assert any(h == 5 and frm == depart for _, h, frm in path[6])
    assert first(b, path, depart, 5)[0] <= k
    key = (
        pr,
        s,
        n,
        b[1][: issue + 1],
        tuple((j, g) for h, j, g in log if h == 8 and j <= issue),
    )
    prefix.setdefault(key, set()).add(marker)
    return mode, marker


def witness(b, path, first, threshold, k, z):
    start = [j + 1 for j, x in enumerate(b[4]) if x >= 3][threshold - 1]
    r = b[4][start : start + 4]
    assert r[0] == 0 and int(all(q >= 3 for q in r[1:])) == z
    assert first(b, path, start + 3, 4)[0] == k - 1


def frames():
    # Signature -+++. Normalize pilot frequency and positive kappa*rho to 1.
    # Components (time, longitudinal) in a local orthonormal frame.
    readers = ((1, 0), (Q(5, 3), Q(4, 3)), (Q(5, 3), -Q(4, 3)))
    w = []
    for t, v in readers:
        assert t * t - v * v == 1
        w.append(Q(t - v))
    for marker in (0, 1):
        trace = [-marker * h * h for h in w]
        for i in range(3):
            for j in range(3):
                for k in range(3):
                    assert (
                        trace[i] * (w[k] / w[i]) ** 2
                        == trace[j] * (w[k] / w[j]) ** 2
                        == trace[k]
                    )
        assert trace == [-marker, -Q(marker, 9), -9 * marker]
    # A nonzero velocity-independent trace fails the transfer.
    assert (w[2] / w[0]) ** 2 != 1


def check(rows, links, first):
    prefix = {}
    results = Counter(detect(r, links, first, prefix) for r in rows)
    assert projection((0, 0, 0)) == projection((0, 2, 1)) == 0
    assert projection((0, 1, 2)) == 1
    assert len(prefix) == 28
    assert all(p == {0, 1} for p in prefix.values())
    frames()
    print(len(prefix), "local prefixes at 8", Counter(map(len, prefix.values())))
    print(len(rows), "first comparisons", dict(results))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    C = run_path(str(HERE / "three_clocks.py"))
    H = run_path(str(HERE / "check_uneven.py"))
    T = C["T"]
    check(
        T["records"]() + C["records"]() + H["records"](T),
        C["G"]["ROUTES"],
        C["A"]["FIRST"],
    )
