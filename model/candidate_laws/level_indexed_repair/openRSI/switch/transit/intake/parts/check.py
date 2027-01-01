"""Recover two reports from delivered marks and check the finite probe examples."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

INTAKE = Path(__file__).resolve().parents[1]
READ = run_path(str(INTAKE / "readings.py"))
TEST = READ["TEST"]
LABELS = ("A", "0", "5", "14", "B")


def measured():
    """Use the registered marks and independently count 75's causal receipts."""
    records = READ["archive"](
        "marks", "d73dbb50af4aaab50411071d5dc321ef5cb6943ebb35a9089dc849e9f781186b"
    )
    sums = READ["archive"](
        "sums", "02538619c3c4eb8e3ebb4b4974a66794b18e2238f6ae652121ecfcabe7548460"
    )
    samples = list(READ["R"]["H"]["panels"]())
    old = {"A": samples[2], "B": samples[3]}
    old.update({str(k): p for k, p in TEST["extra"](old["A"])})
    assert set(records) == {"0", "1"} and set(old) == set(LABELS)
    for mode, cases in records.items():
        assert set(cases) == set(LABELS)
        pairs = []
        for k in LABELS:
            panel = READ["panel"](cases[k], old[k], mode == "1", k)
            pred, _, receipt, edges = TEST["register"](panel)
            words, row = panel
            assert row["start"]["110"][0] == 11 and row["start"]["75"][0] == 40
            marks = cases[k]["front"]["110"]
            pair = []
            for n in (25, 26):
                past = READ["R"]["reached"](pred, receipt[110, n])
                count = sum(words[v][i][0] for v, i in past if v == 75)
                assert count > 0 and marks[n - 12] == 40 + count
                pair.append(marks[n - 12])
            # This link to the two duration tests assumes repeatable delays.
            for key in ("lower", "B") if k == "B" else (k,):
                READ["exact"](key, sums[key], receipt, set(edges))
                ratio = READ["RATIOS"][key]
                assert (ratio > 38) == (pair[0] == 80)
                assert (ratio > 33) == (pair[1] != 81)
            pairs.append(tuple(pair))
        assert pairs == [(80, 82), (78, 81), (79, 81), (76, 81), (78, 80)]
        print("Priority", mode, dict(zip(LABELS, pairs, strict=True)))
        yield tuple(zip(*pairs, strict=True))


def rows(*reports):
    """One linear equation per reported symbol, one column per preparation."""
    return [
        tuple(int(v == label) for v in report)
        for report in reports
        for label in sorted(set(report))
    ]


def rank(matrix):
    basis = {}
    for row in matrix:
        for j in range(len(row)):
            if row[j]:
                if j not in basis:
                    basis[j] = tuple(F(u, row[j]) for u in row)
                    break
                row = tuple(u - row[j] * v for u, v in zip(row, basis[j], strict=True))
    return len(basis)


def partitions(report):
    """All deterministic encodings up to renaming the used symbols."""
    symbols = sorted(set(report))
    for code in product(*(range(i + 1) for i in range(len(symbols)))):
        if all(c <= 1 + max(code[:i]) for i, c in enumerate(code) if i):
            table = dict(zip(symbols, code, strict=True))
            yield tuple(table[x] for x in report)


def bits(report):
    """Every yes or no question this record answers with certainty."""
    symbols = sorted(set(report))
    out = set()
    for answers in product((0, 1), repeat=len(symbols)):
        table = dict(zip(symbols, answers, strict=True))
        out.add(tuple(table[v] for v in report))
    return out


def facts(first, second, x, y):
    constants = {(0,) * 5, (1,) * 5}
    purchase_a = tuple(int(k == "A") for k in LABELS)
    assert bits(first) & bits(second) == constants | {
        purchase_a,
        tuple(1 - v for v in purchase_a),
    }
    for left, right in ((first, second), (first, y), (x, second), (x, y)):
        pair = tuple(zip(left, right, strict=True))
        assert bits(left) | bits(right) <= bits(pair) == bits(LABELS)
        if (left, right) != (first, second):
            assert bits(left) & bits(right) == constants
    assert purchase_a not in bits(x) | bits(y)


def split_spin(first, second):
    """Opposite Z predictions on 0 and 5 survive X by U and Z by V."""
    assert first[1:3] == (78, 79) and second[1:3] == (81, 81)
    for sign in (-1, 1):
        z = (0, sign, -sign, 0, 0)
        for report, means in ((first, (0,) * 5), (second, z)):
            for row in rows(report):
                assert sum(w * m for w, m in zip(row, means, strict=True)) == 0
        assert F(1 + z[LABELS.index("0")], 2) == int(sign == 1)


def ordered_spins():
    """Lüders X, Z and an immediate Z repeat for a probe with mean X = 1/2."""
    signs = (-1, 1)
    half = F(1, 2)
    rho = ((half, half / 2), (half / 2, half))
    x = {s: ((half, s * half), (s * half, half)) for s in signs}
    z = {s: (((1 + s) * half, 0), (0, (1 - s) * half)) for s in signs}

    def multiply(a, b):
        return tuple(
            tuple(i * k + j * m for k, m in zip(*b, strict=True)) for i, j in a
        )

    joint = {}
    for s, t, u in product(signs, repeat=3):
        cell = rho
        for projector in (x[s], z[t], z[u]):
            cell = multiply(multiply(projector, cell), projector)
        joint[s, t, u] = cell[0][0] + cell[1][1]
        assert joint[s, t, u] == F(2 + s, 4) * half * (u == t)
    assert sum(joint.values()) == 1
    pairs = tuple((s, t) for (s, t, _), p in joint.items() if p)
    first, second = zip(*pairs, strict=True)
    assert len(bits(pairs)) == 16
    assert bits(first) & bits(second) == {(0,) * 4, (1,) * 4}
    assert all(t == u for (_, t, u), p in joint.items() if p)
    assert sum(p for (_, _, u), p in joint.items() if u == 1) == F(1, 2)
    for s in signs:
        assert sum(joint[s, t, 1] for t in signs) == F(2 + s, 8)


def support(first, second):
    x = tuple(min(m, 79) for m in first)
    y = tuple(int(m == 81) for m in second)
    facts(first, second, x, y)
    split_spin(first, second)
    assert tuple(zip(x, y)) == ((79, 0), (78, 1), (79, 1), (76, 1), (78, 0))
    assert (
        rank(rows(first, second)) == rank(rows(first, y)) == rank(rows(x, second)) == 5
    )
    assert rank(rows(x, y)) == 4
    flag = tuple(int(p == (79, 0)) for p in zip(x, y))
    assert flag == tuple(int(m == 80) for m in first)
    assert rank(rows(x, y, flag)) == 5
    counts = Counter()
    paired = Counter()
    for a, b in product(partitions(first), partitions(second)):
        n = len(set(a)) + len(set(b))
        r = rank(rows(a, b))
        counts[n, r] += 1
        if len(set(zip(a, b))) == 5:
            paired[len(set(a)), len(set(b)), r] += 1
    assert sum(counts.values()) == 75
    assert paired == {(3, 2, 4): 2, (3, 3, 5): 3, (4, 2, 5): 2, (4, 3, 5): 1}
    assert min(n for n, r in counts if r == 5) == 6
    return rows(x, y)


def probe(matrix):
    # In label order use the two opposite Bloch assignments +/- sign * u.
    # 14 has a maximally mixed probe. Both alternatives give identical reports.
    signs = (1, 1, -1, 0, -1)
    assert all(sum(v * s for v, s in zip(row, signs)) == 0 for row in matrix)
    assert sum(abs(s) for s in signs) == 4
    # For a nonzero cell the midpoint forecast has Bloch vector zero.
    # u=(a,0,b)/sqrt(q). Work with squared distances to avoid rounding.
    for a, b, q in ((1, 0, 1), (1, 1, 2)):
        assert a * a + b * b == q
        cost = F(sum(abs(s) for s in signs), len(signs))
        trace2 = cost**2 * F(a * a + b * b, 4 * q)
        fair2 = cost**2 * F((abs(a) + abs(b)) ** 2, 16 * q)
        # Joint noisy X,Z readout. The sum runs over all four outcomes.
        total = sum(abs(s * a + t * b) for s, t in product((-1, 1), repeat=2))
        joint2 = cost**2 * F(total**2, 128 * q)
        # Lüders X followed by sharp Z splits each X outcome in half.
        sequential2 = cost**2 * F(a * a, 4 * q)
        assert trace2 == F(4, 25)
        assert fair2 == F(2 if b else 1, 25)
        assert joint2 == F(1 if b else 2, 25)
        assert sequential2 == F(2 if b else 4, 25)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    for raw in measured():
        probe(support(*raw))
    ordered_spins()
    print(
        "Both raw marks distinguish A from the rest. The shorter pairs share only constants."
    )
    print("Immediate Z repeat agrees with the second memory. Its marginal is fair.")
    print("75 encodings per priority. Minimum six symbols in total.")
    print("Squared errors for the sharp examples: 4/25, 2/25, 2/25, 4/25.")
