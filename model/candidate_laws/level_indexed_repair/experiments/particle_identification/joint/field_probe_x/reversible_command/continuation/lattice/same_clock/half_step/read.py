"""Predict lag counts, recover the local readings and verify both signed ledgers."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import pairwise, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CLOCK = HERE.parent
R = run_path(str(CLOCK / "replay.py"))
N = R["N"]
AXES = ((1, 0), (0, 1), (1, 1), (1, -1))
GRID = tuple(product(range(3), repeat=2))
PAIR = tuple("".join(w) for w in product("NWPZ", repeat=2))
WEIGHTS = dict(zip(PAIR, (3, 4, 4, 1, 4, 3, 3, 2, 4, 3, 3, 2, 1, 2, 2, 7), strict=True))
DIGEST = "06dd12cfdc8e772e7401c8194e596c75b3f72112f967040b8b1f858b608a5f4a"


def load():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    return json.loads(raw)


def observe(record, code):
    """Only N's uninterrupted stream and the commissioned report."""
    answers = tuple(R["decode"](bytes.fromhex(record["words"][str(N)]), code))
    assert len(answers) == 20737
    return [R["reading"](R["BEGIN"])] + [R["reading"](s) for s, _ in answers], answers


def count(s, t, control):
    if control:
        return 1 + 2 * int(s[0] == t[0]) + int(s == t)
    if s == t:
        return 16
    if s[0] == t[0]:
        return 7
    return 1 if s[1] == t[1] else 4


def question(axis, s):
    a, b = axis
    return (a * s[0] + b * s[1]) % 3


def score(series, control=False):
    """All 729 predictions on adjacent triples. No wrap or donor strings."""
    choices = 16 if control else 48
    size = 9 * choices**2
    assert len(series) == size + 2
    triple = Counter(zip(series[:-2], series[1:-1], series[2:], strict=True))
    for x, y, z in product(GRID, repeat=3):
        assert triple[x, y, z] == count(x, y, control) * count(y, z, control)

    predictions = {}
    for axis in AXES:
        expected = (
            F(7, 16)
            if axis == (1, 0)
            else F(1, 16)
            if axis == (0, 1) or control
            else F(1, 4)
        )
        for value in range(3):
            f = [3 * int(question(axis, s) == value) - 1 for s in series]
            lags = tuple(
                F(
                    sum(x * y for x, y in zip(f[:size], f[k : k + size], strict=True)),
                    2 * size,
                )
                for k in (0, 1, 2)
            )
            assert lags == (1, expected, expected**2)
            assert lags[2] != 2 * lags[1] ** 2 - 1
        predictions[axis] = expected
    return predictions


def half_step():
    """Entries of the positive square root as pairs (a, b) for (a + b√7)/36."""

    def entry(s, t):
        a, b, left, right = (
            3 * int(question(k, s) == question(k, t)) - 1 for k in AXES
        )
        return (4 + b + 2 * (left + right), a)

    for s, t in product(GRID, repeat=2):
        base = radical = 0
        for u in GRID:
            a, b = entry(s, u)
            c, d = entry(u, t)
            base += a * c + 7 * b * d
            radical += a * d + b * c
        assert radical == 0 and base * 48 == 36**2 * count(s, t, False)
    # The entry (2−√7)/36 cannot be a conditional frequency.
    assert entry((0, 0), (1, 0)) == (2, -1) and 2**2 < 7


def check():
    """Direct detector checks on both mounts, with the old independent control."""
    data = load()
    code = R["table"]()
    first, _ = observe(data["5/1"], code)
    second, _ = observe(data["6/-1"], code)
    assert first == second
    rates = score(first)
    original = run_path(str(CLOCK / "held.py"))["later"]()
    control = score(original, control=True)
    a, b, left, right = (rates[k] for k in AXES)
    assert a == control[AXES[0]] and b == control[AXES[1]]
    assert left == right and left**2 == b and a > left
    # The report decoded at credit seven is also the retained answer at credit 14.
    assert sum(x != y for x, y in pairwise(first[:-1])) == 13824
    half_step()
    return tuple(rates.values())


def audit():
    """Independent two-sided payment reconstruction and enrollment audit."""
    data = load()
    code = R["table"]()
    _, later, _ = R["TEST"]["local_reader"]()
    for i in range(2):
        assert Counter(
            {v: sum(c for w, c in WEIGHTS.items() if w[i] == v) for v in "NWPZ"}
        ) == dict.fromkeys("NWPZ", 12)
    for mount, lab in R["LAB"]["read"]("books.json.gz").items():
        row = data[mount]
        _, answers = observe(row, code)
        whole = R["audit"](
            lab, row, data["pairs"], answers, later, payment_count=1625265
        )
        assert all(receipts == 14 for *_, receipts, _ in whole)
        enrollment = Counter(
            (s, d + e, f + g) for (s, d, e, *_), (_, f, g, *_) in pairwise(whole)
        )
        assert len(enrollment) == 9 * 16**2
        for s, x, y in product(R["CUTS"], PAIR, PAIR):
            assert enrollment[s, x, y] == WEIGHTS[x] * WEIGHTS[y]
        print(mount, len(whole) - 1, "windows, 1625265 payments", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("A B A+B A-B", check(), flush=True)
    audit()
