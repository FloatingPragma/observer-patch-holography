"""Count changes of destination causally enclosed by each observer's own receipts."""

from collections import Counter
from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
import json
from math import atan, cos, hypot, pi, sin, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
EX = (
    HERE.parents[1]
    / "reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange"
)
P = run_path(str(EX.parents[1] / "plan.py"))
DRIVES = "ca4bda8fdc27a93df4b947952d74ed48e01a52a29d07ae732a393d43775070fc"
PANEL = "30251170b43298fcbcd99198dc8603ec7d034cbc3ab37ac8ed466e6fff42b2b5"


def load(file, digest):
    raw = decompress(file.read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def decode(r, q):
    slots = P["slots"](r[0])
    return {
        u: tuple(
            -P["NEAR"][i][v] if v < 3 else slots[u][v - 3] for v in bytes.fromhex(q[i])
        )
        for i, u in enumerate(P["IDS"])
    }


def after(w, path, n):
    for u, v in zip(path, path[1:]):
        first = w[u].index(-v, n)
        issue = w[u][:first].count(-v)
        n = [i for i, x in enumerate(w[v]) if x == u][issue] + 1
    return n


def before(w, path, n):
    for u, v in reversed(list(zip(path, path[1:]))):
        last = max(i for i, x in enumerate(w[v][:n]) if x == u)
        issue = w[v][:last].count(u)
        n = [i for i, x in enumerate(w[u]) if x == -v][issue]
    return n


def bracket(w, path):
    """Send strictly after first receipt, return no later than the last."""
    a = [i for i, x in enumerate(w[path[0]]) if x > 0]
    i = after(w, path, a[0] + 1)
    j = before(w, path[::-1], a[-1] + 1)
    p = w[path[-1]]
    labels = [-v for v in p[i:j] if v < 0]
    assert len(labels) >= 3
    assert all(len(set(labels[t : t + 3])) == 3 for t in range(len(labels) - 2))
    start = 1 + sum(v < 0 for v in p[:i])
    return len(a), start, start + len(labels) - 1, len(labels) - 1


def contrasts():
    ans = Counter()
    for row, q in zip(
        load(EX / "two_readings.json.gz", PANEL),
        load(HERE / "drives.json.gz", DRIVES),
        strict=True,
    ):
        # Count the clearance as segment zero.
        w = decode(row, q[3])
        u = 10 if row[2] == row[3] else 3
        for i, tape in w.items():
            for j in w:
                assert tape.count(-j) == w[j].count(i)
            assert sum(1 if v < 0 else -1 for v in tape) == 103 * (i == u)
        left = (19, 8, 3, 10) if u == 10 else (19, 8, 3)
        right = (40, 23, 10) if u == 10 else (40, 23, 10, 3)
        ans[u, bracket(w, left), bracket(w, right)] += 1
    assert ans == Counter(
        {
            (10, (10, 40, 141, 101), (22, 7, 142, 135)): 144,
            (3, (22, 16, 141, 125), (10, 16, 142, 126)): 144,
        }
    )


def contacts():
    # Numerical checks at the contacts. Global validity uses the proof in TRIPLE.
    a = -4 * pi / 9
    b = -2 / 3 - 4 * pi / (9 * sqrt(3))
    d = a / 2
    e = -2 / 3 + 2 * pi / (9 * sqrt(3))
    phi = pi - atan(a / b)
    assert 3 * pi / 4 < phi < pi
    assert hypot(a, b) < 2.1 and hypot(d, e) < 0.76
    assert cos(pi / 8) > 0.92 and 2.1 + 2.1 / 0.92 + 0.76 < 7 * pi / 4
    for j in (0, 1, 2):
        x = 2 * j * pi / 3
        h = x - 2 * pi / 3 - a * cos(x) - b * sin(x) - d * cos(2 * x) - e * sin(2 * x)
        derivative = (
            1 + a * sin(x) - b * cos(x) + 2 * d * sin(2 * x) - 2 * e * cos(2 * x)
        )
        assert abs(h) < 1e-12 and abs(derivative - 3 * (j == 0)) < 1e-12
    # Two-label control at three equally spaced times.
    overlaps = [(1 + cos(pi * j)) / 2 for j in (0, 1, 2)]
    assert overlaps == [1, 0, 1] and pi < 4 * pi / 3


def long_cost():
    # Check every possible first unequal pair on the reported windows.
    # Cost minus uniform minimum is 16/3 - (4/3 + singletons/6) pi.
    for k in (101, 135, 125, 126):
        for i in range(k - 1):
            j = k - i - 2
            singles = i % 2 + j % 2
            pairs = i // 2 + j // 2
            assert 2 * pairs + singles + 2 == k
            lost = Q(2 * k, 3) - Q(4 * pairs, 3) - Q(singles, 2)
            assert lost <= Q(5, 3) and Q(16, 3) > lost * Q(22, 7)
    # A repeated three-level phase readout visits all three basis states.
    for a in range(3):
        z = (
            sum(
                complex(cos(2 * pi * a * b / 3), sin(2 * pi * a * b / 3))
                for b in range(3)
            )
            / 3
        )
        assert abs(z - (a == 0)) < 1e-12


def exterior():
    # Ratios only. Three exterior radii for light and two for release.
    for m in (Q(0), Q(1, 50), Q(1, 8)):
        for lam in (Q(-1, 40), Q(0), Q(1, 40)):
            f = [1 - 2 * m / j - lam * j * j for j in (1, 2, 3)]
            assert min(f) > 0
            u, v = f[1] / f[0] - 1, f[2] / f[0] - 1
            delta = 2 * u - 3 * v / 4
            y = 1 + (7 * delta - u) / 3
            assert delta == m / f[0] and y == 1 / f[0]
            a = m - lam
            b = m / 2 - 4 * lam
            assert (8 * a - 2 * b) / 7 == delta / y
            assert 1 - (17 * a - 6 * b) / 7 == 1 / y
            if m == Q(1, 50) and lam == Q(1, 40):
                assert u < 0 < delta


def check():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    contrasts()
    contacts()
    long_cost()
    exterior()
    print("576 causal intervals, both arms and 9 exterior controls")


if __name__ == "__main__":
    check()
