"""Predict a single terminal receipt from three junction tests and two calibrations."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

TERMINAL = run_path(str(Path(__file__).resolve().parents[1] / "read.py"))
Z, L, R, M, N, T = 0, 1, 2, 4, 7, "T"
SEEDS = (Z, R, N, T)
SETTINGS = (Z, L, M)
HALF = F(1, 2)


def predict(rows, calibration):
    """Input is just twelve signed means and the two N calibration fractions."""
    assert set(rows) == set(SEEDS)
    assert rows[Z] == (1, -HALF, -HALF)
    for seed, test in ((R, 1), (N, 2)):
        assert rows[seed][0] == rows[seed][test] == -HALF
        score = rows[Z][0] - rows[Z][test] - rows[seed][0] - rows[seed][test]
        assert score == F(5, 2)

    # B_R = -Z-L and B_N = -Z-M. The transverse inner product must vanish.
    lm = -rows[Z][2] - rows[R][2]
    assert lm == -rows[Z][1] - rows[N][1] == F(1, 4)
    assert 4 * lm + 2 * sum(rows[Z][1:]) + 1 == 0

    # T coordinates in Z,X,Y with transverse entries scaled by sqrt(3).
    z, left, middle = rows[T]
    a, b = 2 * left + z, 2 * middle + z
    assert z * z + (a * a + b * b) / 3 == 1 and a * b != 0
    # On B_N's positive subspace the compression of B_T is overlap*I.
    overlap = -(z + b) / 2
    rate, dark = calibration
    assert 0 < rate <= 1 and dark == 0
    return rate * (1 + overlap) / 2, rate * (1 - overlap) / 2


def controls(poles):
    """First exchange two tickets. Then preserve even the training transcripts."""
    plus, minus = map(list, poles)
    a, b = (7, 7), (7, 1)
    assert a[0] == b[0] and a[1].bit_count() % 2 == b[1].bit_count() % 2 == 1
    plus.remove(a)
    minus.remove(b)
    plus.append(b)
    minus.append(a)
    assert Counter(plus + minus) == Counter(poles[0] + poles[1])
    yield plus, minus

    changed = []
    for negative, tickets in enumerate(poles):
        counts = Counter(tickets * 2)
        for v, first in counts:
            if v == 7 and first.bit_count() % 2 == negative:
                continue
            coefficient = {1: 1, 2: -1, 5: -1, 6: -1, 7: 2}[v]
            counts[v, first] += coefficient * (-1 if first & 2 else 1)
        assert min(counts.values()) >= 0 and counts.total() == 128
        changed.append(list(counts.elements()))
    yield tuple(changed)


def audit(lab):
    outside = TERMINAL["exterior"](lab)
    root, _, end, _ = TERMINAL["audit"](lab, outside)
    records = lab["records"]
    enroll = TERMINAL["Q"]["enroll"]
    sources = {i: tuple(list(enroll(i, n)) for n in (False, True)) for i in SEEDS}

    def keys(tickets, s, flip=0):
        return [f"{v}{first}{flip}{s}" for v, first in tickets]

    def junction(tickets, s, flip=0):
        votes = (
            TERMINAL["R"]["observe"](bytes.fromhex(records[key][str(root)]))
            for key in keys(tickets, s, flip)
        )
        return F(sum(votes), len(tickets))

    def clicks(poles):
        def rate(tickets):
            events = (
                TERMINAL["observe"](bytes.fromhex(records[key][str(end)])) == 5
                for key in keys(tickets, N)
            )
            return F(sum(events), len(tickets))

        return tuple(rate(tickets) for tickets in poles)

    def exterior(tickets, s, flip=0):
        # All external books including every prefix, pooled by actual multiplicity.
        counts = Counter(
            tuple(records[key][u] for u in outside) for key in keys(tickets, s, flip)
        )
        return {books: F(n, len(tickets)) for books, n in counts.items()}

    rows = {}
    for i, (plus, minus) in sources.items():
        rows[i] = tuple(junction(plus, s) for s in SETTINGS)
        assert rows[i] == tuple(-junction(minus, s) for s in SETTINGS)
    calibration = clicks(sources[N])
    assert calibration == (F(1, 4), 0)
    forecast = predict(rows, calibration)
    assert forecast == (F(1, 64), F(15, 64))

    # Read the T terminal at N only for comparison after computing the forecast.
    original = sources[T]
    assert clicks(original) == forecast
    alternatives = tuple(controls(original))
    for flip in (0, 1):
        for s in range(8):
            balanced = exterior(original[0] + original[1], s, flip)
            for i in (Z, R, N):
                plus, minus = sources[i]
                assert exterior(plus + minus, s, flip) == balanced
            for factor, alternative in enumerate(alternatives, 1):
                assert exterior(alternative[0] + alternative[1], s, flip) == balanced
                for before, after in zip(original, alternative, strict=True):
                    assert junction(before, s, flip) == junction(after, s, flip)
                    if factor == 2 and flip == 0:
                        same = exterior(before, s) == exterior(after, s)
                        assert same == (s not in (5, N))

    for alternative in alternatives:
        assert clicks(alternative) == (0, F(1, 4))
    return root, end, forecast


def check():
    labs = TERMINAL["archive"]()
    assert [lab["mount"] for lab in labs] == [[4, 1], [5, 1], [6, -1]]
    results = tuple(audit(lab) for lab in labs)
    assert [r[:2] for r in results] == [
        (1028, 1024),
        (32674306, 32674308),
        (32674306, 32674308),
    ]
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
