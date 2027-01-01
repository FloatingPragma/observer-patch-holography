"""PC-001823. Read the two original placements and test the early controls."""

from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BOOKS = ROOT / (
    "experiments/particle_identification/joint/field_probe_x/reversible_command/"
    "continuation/lattice/same_clock/peer/two_returns"
)

# Launch index i and grant count k. The scoring family uses k+4.
RECIPES = ((1, 0), (2, 2), (1, 1), (7, 2), (2, 0))


def archive(name, digest):
    data = decompress((BOOKS / (name + ".json.gz")).read_bytes())
    assert sha256(data).hexdigest() == digest
    return json.loads(data)


def arm(direct, middle, leaf, p, m, z):
    """Update every admissible pair of hands and leaf inventory."""

    def step(state):
        a, b, ready = state
        paid = int(ready and leaf[b] == m)
        n = direct + paid
        destinations = [middle[(a + i) % 3] for i in range(n)]
        return ((a + n) % 3, (b + ready) % 3, int(z in destinations)), int(
            p in destinations
        )

    domain = set(product(range(3), range(3), range(2)))
    for _ in range(2):
        domain = {step(state)[0] for state in domain}
    assert len(domain) == 8 and {step(state)[0] for state in domain} == domain
    for start in domain:
        state, bits = start, []
        for _ in range(8):
            state, bit = step(state)
            bits.append(bit)
        assert state == start and sum(bits) == 3 * direct
        if direct == 2:
            assert bits[:4] == bits[4:]


def screen(lab):
    p, h, d, s, x, f, y = lab["sites"]
    chart = {int(k): v for k, v in lab["chart"].items()}
    assert all(u % 2 == 0 for u in (p, d, x, y))
    assert all(u % 2 == 1 for u in (h, s, f))
    assert set(chart[p][1]) == {h, s, f}
    assert p in chart[h][0] and set(chart[p][0]) == {h, s, f}
    assert f in chart[d][0] and 321 - 106 * 3 >= 1
    for m, z, donors in ((s, x, {p}), (f, y, {p, d})):
        assert {v for v in chart[m][1] if v >= 0} == donors | {z}
        assert [v for v in chart[z][1] if v >= 0] == [m]
        assert chart[z][0].count(m) == 1 and chart[m][0].count(z) == 1
        assert chart[m][0].count(p) == 1
        assert all(chart[q][0].count(m) == 1 for q in donors)
        arm(len(donors), chart[m][0], chart[z][0], p, m, z)


def local(lab, key, group, field):
    """Read one complete P intake. Never use any group later than requested."""
    p, h, _, s, _, f, _ = lab["sites"]
    code = lab["chart"][str(p)][1]
    word = bytes.fromhex(lab["runs"][key]["words"][str(p)])
    parts = word.split(bytes(range(3)), group + 1)
    assert not parts[0] and len(parts) == group + 2
    current = parts[group]
    assert all(g.count(3 + code.index(h)) == 1 for g in parts[1:-1])
    assert len(set(current)) == len(current) and set(current) <= {3, 4, 5}
    return int(3 + code.index((s, f)[field]) in current)


def read_control(lab, key, g, assay):
    def bit(i, j):
        return local(lab, key, g + i, j)

    if assay == "launch":
        return bit(0, 0), bit(0, 1)
    if assay == "slow":
        return bit(-2, 0)
    if assay == "fast":
        return bit(8 + 2, 1)
    assert assay == "first"
    return bit(16 + 3, 0) ^ bit(16 + 3, 1)


def mixture(theta, crossed):
    """Return weights of the five recipes, conditional on each launch block."""
    b = Q(1, 2)
    if crossed:
        return (
            (1 - theta, theta, 0, 0, 0),
            (theta, 1 - theta, 0, 0, 0),
            (0, 0, 0, 0, 1),
        )
    return ((b - theta, theta, b, 0, 0), (theta, b - theta, 0, b, 0), (0, 0, 0, 0, 1))


def bounds(x, a, b, error=0):
    lower = max(0, x + abs(a - b) - 1 - error)
    upper = min(x, 1 - abs(1 - a - b) + error)
    return lower, upper


def audit(books, theta, crossed):
    # Each control uses a separate statistic. No paired control frequencies.
    weights = (Q(1, 4), Q(1, 4), Q(1, 2))
    pooled = [Q(0)] * 3
    lo = hi = Q(0)
    for block, (w, row) in enumerate(
        zip(weights, mixture(theta, crossed), strict=True)
    ):
        assert sum(row) == 1 and min(row) >= 0
        means = []
        for i, assay in enumerate(("first", "slow", "fast")):
            mean = sum(
                r * read_control(*book, assay)
                for r, book in zip(row, books, strict=True)
            )
            pooled[i] += w * mean
            means.append(mean)
        beta = theta if crossed else Q(1, 2) + theta
        assert (
            tuple(means)
            == ((1, theta, beta), (1, 1 - theta, 1 - beta), (0, 1, 1))[block]
        )
        m, n = bounds(*means)
        lo += w * m
        hi += w * n
    assert pooled == [Q(1, 2), Q(3, 4), Q(3, 4)]
    assert bounds(*pooled) == (0, Q(1, 2))
    assert (lo, hi) == ((0, theta) if crossed else (Q(1, 4), Q(1, 4) + theta))
    return lo, hi


def target(books, theta, crossed):
    r = j = Q(0)
    for w, row in zip(
        (Q(1, 4), Q(1, 4), Q(1, 2)), mixture(theta, crossed), strict=True
    ):
        for u, book in zip(row, books, strict=True):
            lab, key, g = book
            first = local(lab, key, g + 24 + 3, 0) ^ local(lab, key, g + 24 + 3, 1)
            assert first == read_control(*book, "first")
            a, b = [local(lab, key, g + 24 + 6, i) for i in (0, 1)]
            assert (a, b) == (read_control(*book, "slow"), read_control(*book, "fast"))
            r += w * u * (a ^ b)
            j += w * u * first * (a ^ b)
    assert j == r == (0 if crossed else Q(1, 4))
    return j, r


def sharpness(n=4):
    # Enumerate all n equiprobable rows with unknown dependence, allowing one
    # mismatched forecast on any row. Bounds should be sharp at each tuple.
    outcomes = {}
    bits = tuple(product(range(2), repeat=n))
    for X, A, B, Y in product(bits, repeat=4):
        m = sum(a ^ b ^ y for a, b, y in zip(A, B, Y, strict=True))
        j = sum(x * y for x, y in zip(X, Y, strict=True))
        for budget in range(m, n + 1):
            key = (sum(X), sum(A), sum(B), budget)
            outcomes.setdefault(key, set()).add(j)
    assert len(outcomes) == (n + 1) ** 4
    for key, values in outcomes.items():
        assert bounds(*(Q(v, n) for v in key)) == (Q(min(values), n), Q(max(values), n))
    return len(outcomes)


def check():
    first = archive(
        "books", "f9e2f99c56551fe117744ebf8a60c8326e8474ee79156c7ddf73e5b089b29773"
    )
    other = archive(
        "pause/pulses",
        "40a4e5144b0b96d3aa02441ff7b2578cd39cbcdbbf2ef7945e021bacdcb7e794",
    )
    assert len(first) == len(other) == 2
    print("Finite sharpness checks", sharpness())
    for j, (base, follow) in enumerate(zip(first, other, strict=True)):
        assert base["sites"] == follow["sites"]
        assert base["sites"][0] == (662994, 1728332)[j]
        for lab in base, follow:
            screen(lab)
        early, late = [], []
        for i, k in RECIPES:
            g = 33 + i + j
            early.append((follow, str(k), g) if k else (base, "free", g))
            late.append((follow, str(k + 4), g))
        for book in early + late:
            lab, key, g = book
            for offset in (0, 8, 16, 24):
                assert read_control(lab, key, g + offset, "launch") == (0, 1)
        for theta, crossed in product((Q(0), Q(1, 32), Q(1, 4)), (False, True)):
            lo, hi = audit(early, theta, crossed)
            assert audit(late, theta, crossed) == (lo, hi)
            j_mass, r = target(late, theta, crossed)
            assert lo <= j_mass <= hi
            print(
                base["sites"][0],
                "crossed" if crossed else "matched",
                "theta",
                theta,
                "interval",
                lo,
                hi,
                "joint",
                j_mass,
                "return",
                r,
            )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    check()
