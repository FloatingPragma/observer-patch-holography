"""Decide equality for the quarter band on observer 19's 14 records."""

from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

CUT = run_path(str(Path(__file__).with_name("cuts.py")))
BASE = CUT["BASE"]
clash, width = CUT["clash"], CUT["width"]


def quarter_device(w, D, i):
    # Merge the 19 offsets 2..20 and 21..39, including the differing bit.
    assert i == 20 and D == w.rindex("1") + 2
    assert w[2:20] == w[21:39] and w[20] != w[39]
    state = [j if j < 21 else j - 19 for j in range(D)]
    states = sorted(set(state))
    assert states == list(range(D - 19))
    edges = {s: set() for s in states}
    for j, s in enumerate(state):
        edges[s].add((w[j], state[min(j + 1, D - 1)]))
    assert [s for s in states if len(edges[s]) == 2] == [20]
    p = Counter({state[0]: Q(1)})
    for bit in w:
        after = Counter()
        for s, mass in p.items():
            for out, dest in edges[s]:
                if out == bit:
                    after[dest] += mass / len(edges[s])
        p = after
    assert sum(p.values()) == Q(1, 4)


def alternatives(w, D, i, b, c, d):
    """Prove strictness up to d by the two half-probability cuts."""
    a = i + 1
    E = [w[j:a] for j in range(i)]
    assert b == i + 19 and width(E) == i
    assert width(E + [w[i : a + 1]]) == i + 1
    # t <= i, then i < t <= b. The first wait cannot fit.
    assert all(clash(w[h:j], w[j:]) for h in range(i) for j in range(a, D))
    assert 2 * (d - (D - a)) < i and d - (D - b) < i
    # t > b and v <= i. The first conflicting bit comes by one
    # use after the next tick. Test the two possible endpoints.
    for end in (b, c):
        assert all(clash(x, w[j : end + 1]) for x in E for j in range(a, end))
    assert i + 1 + D - (b + 1) > d
    assert i + (b - a) + D - (c + 1) > d
    assert i + (c - a) > d
    # v > i. Early strict prefixes and later half-mass suffixes.
    leftover = [
        v for v in range(i + 1, D + 1)
        if width([w[j : v - 1] for j in range(v - 1)]
                 + [w[j:] for j in range(v, D)]) <= d
    ]
    if not leftover:
        return
    assert (i, b, c, D, d) == (24, 43, 55, 68, 45)
    assert leftover == [54, 55, 66, 67, 68]
    # v >= 66. Last wait.
    assert w[c:67] == "0" * 11 + "1"
    last = [w[j:c] for j in range(c)
            if all(clash(w[j:c], w[h:]) for h in range(c, 67))]
    assert width(last) == 43 and 2 * (d - width(last)) < 12
    # v in {54,55}, t <= 56. Second wait.
    assert all(clash(w[h:j], w[j:]) for h in range(a, b) for j in range(56, D))
    assert width(E + [w[j:] for j in range(56, D)]) == i + D - 56
    assert d - (i + D - 56) < b - a
    # v in {54,55}, t >= 57. Three aligned waits.
    triple(w, d)


def triple(w, d):
    E = [w[j:25] for j in range(24)] + [w[j:44] for j in range(25, 31)]
    tau = "0" * 11 + "1"
    gap = ["0" * r + "10" for r in range(12)]
    assert width(E + gap) == 42
    for r in range(12):
        x, y, z = (w[t - r :] for t in (42, 54, 66))
        assert [x, y, z] == ["0" * r + "1" + tau * n + "0" * 33 for n in (2, 1, 0)]
        assert x[:12] == y[:12] == z[:12]
        assert (x[12:], y[12:], z[12:]) == (y, z, "0" * (22 + r))
        assert all(clash(x, label) for label in (y, z, z[12:]))
        assert all(clash(u, label) for u in E for label in (y, z))
    free = d - 42
    assert 12 - 2 * free > free


def check():
    counts = Counter()
    for w in sorted(BASE["records"](), reverse=True):
        i, a, b, c, e = (j for j, bit in enumerate(w, 1) if bit == "1")
        D = BASE["complexity"](w)
        assert len(w) == 100 and a == i + 1 and b == i + 19
        low, high = (D + 1) // 2, (2 * D - 1) // 3
        top = min(D - 20, high)
        alternatives(w, D, i, b, c, top)
        assert low <= top
        counts["strict"] += top - low + 1
        if top < high:
            quarter_device(w, D, i)
            counts["equal"] += high - top
        print((i, c, e), D, (low, top), list(range(top + 1, high + 1)))
    assert counts == {"strict": 150, "equal": 6}
    print(counts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
