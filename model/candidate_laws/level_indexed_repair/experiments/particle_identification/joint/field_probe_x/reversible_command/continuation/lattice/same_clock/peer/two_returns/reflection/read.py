"""Reflection checks at P, using only consecutive recorded dates at every lag."""

from collections import Counter
from fractions import Fraction as R
from gzip import decompress
import json
from pathlib import Path
from runpy import run_path

SOURCE = Path(__file__).resolve().parents[1]
BOOK = run_path(str(SOURCE / "read.py"))
EXPECTED = {
    # Covariances times 64 over contact lags 0..4, and times 289 at receipt lag 8.
    "free": ([15, -1, -1, -1, -9], -49),
    "F": ([15, -9, -1, 7, -9], -15),
    "Y": ([15, 7, -1, -9, -9], -36),
}


def collect(lab, arm):
    p, h, _, s, _, f, _ = lab["sites"]
    chart = lab["chart"][str(p)][1]
    word = bytes.fromhex(lab["runs"][arm]["words"][str(p)])
    intake = BOOK["groups"](word)[23:88]
    q = []
    held = []
    for group in intake:
        payers = [chart[k - 3] for k in group]
        assert payers.count(h) == 1 and set(payers) <= {h, s, f}
        if q:
            # Only the preceding complete group is available at every receipt.
            held.extend([q[-1]] * len(payers))
        a, b = payers.count(s), payers.count(f)
        assert max(a, b) <= 1
        q.append((a - b) ** 2)
    return q[1:], held


def windows(v, n, start):
    return Counter(tuple(v[j : j + n]) for j in range(start, start + n))


def audit(v, n):
    assert len(v) == 8 * n
    template, unseen = v[:n], v[n:]
    counts = windows(unseen, n, 0)
    assert len(counts) == n
    reversible = counts == Counter({w[::-1]: c for w, c in counts.items()})
    assert all(windows(unseen, n, k) == counts for k in range(5 * n + 1))

    # Forecast by repeating the first turn. Only the predictor uses wraparound.
    predicted = template * 7
    assert predicted == unseen
    mu = R(sum(template), n)
    assert 0 < mu < 1
    c = []
    for k in range(6 * n + 1):
        a = unseen[:n]
        b = unseen[k : k + n]
        assert R(sum(a), n) == R(sum(b), n) == mu
        pairs = Counter(zip(a, b, strict=True))
        assert pairs == Counter((template[i], template[(i + k) % n]) for i in range(n))
        c.append(R(pairs[1, 1], n) - mu**2)
    assert c[0] == mu * (1 - mu) == c[n] and c[1] < c[0]
    # A single undamped sinusoid with random phase would obey the double angle.
    assert c[2] != 2 * c[1] ** 2 / c[0] - c[0]
    return reversible, c


def reversible_control(q, c):
    """Two-state equilibrium chain fitted to the complete Y adjacent-pair table."""
    table = Counter(zip(q[8:16], q[9:17], strict=True))
    assert table == {(0, 0): 2, (0, 1): 1, (1, 0): 1, (1, 1): 4}
    pi = (R(3, 8), R(5, 8))
    eigen = R(7, 15)

    def step(i, j, lag):
        return pi[j] + eigen**lag * (int(i == j) - pi[j])

    for i, j in table:
        assert pi[i] * step(i, j, 1) == R(table[i, j], 8) == pi[j] * step(j, i, 1)
        assert step(i, j, 2) == sum(step(i, k, 1) * step(k, j, 1) for k in (0, 1))
    control = [pi[1] * step(1, 1, k) - pi[1] ** 2 for k in range(len(c))]
    assert control[:2] == c[:2]
    assert all(x == c[0] * eigen**k for k, x in enumerate(control))
    assert control[2] == R(49, 960) == c[1] ** 2 / c[0] == c[2] + R(1, 15)


def check():
    original = BOOK["check"]()
    results = {}
    for lab in json.loads(decompress((SOURCE / "books.json.gz").read_bytes())):
        for arm, (target, late) in EXPECTED.items():
            q, held = collect(lab, arm)
            rev, c = audit(q, 8)
            hold_rev, r = audit(held, 17)
            assert rev == (arm != "free") and hold_rev == (arm == "Y")
            assert [64 * x for x in c[:5]] == target
            assert c[2] == R(-1, 64) and c[4] == R(-9, 64)
            assert 289 * r[8] == late < 0
            if arm == "Y":
                reversible_control(q, c)
            results[lab["sites"][0], arm] = (c[2], r[8])
    assert len(results) == 6 and results.keys() == original.keys()
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for key, pair in check().items():
        print(*key, *map(str, pair))
