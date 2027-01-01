"""Predict matched pairs at P and compare the books of P, H and D."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

ARMS = (
    Path(__file__).resolve().parents[2]
    / "experiments/particle_identification/joint/field_probe_x/reversible_command"
    / "continuation/lattice/same_clock/peer/two_returns/orbit/source/rails/cycle/arms"
)
READER = run_path(str(ARMS / "check.py"))
M = (8, 2, 4, 6, 0, 6, 4, 2)
S = {0, 2, 5, 7}
RING = range(8)
STARTS = range(16, 52, 5)


def forecast(r):
    """Adjacent pair counts from the two marginals and two equal signs."""
    a, b = M[r % 8], M[(r + 1) % 8]
    both = (a + b - 6) // 2
    assert both in (0, 2) and (both == 2) == (r % 8 in S)
    return Counter(
        {(1, 1): both, (1, -1): a - both, (-1, 1): b - both, (-1, -1): 2 - both}
    )


def sign(label, k):
    return 1 if (label - k) % 8 in S else -1


def predicted_record(d):
    return Counter(
        (tuple(sign(t, k) for k in range(9)), b)
        for t, b in product(RING, (-1, 1))
        if (d + t) % 8 in S
    )


def rival(r, u, v):
    """Independently choose where each half of the alternating word switches."""
    half, i = divmod(r % 8, 4)
    edge = (u, v)[half]
    return (-1) ** (half + i) * (1 if i < edge else -1)


def separate_detector(vectors, rivals):
    """Check both marginal operators and every rival four-grant table."""
    for k in RING:
        # Unit vectors are stored doubled. These overlaps are in quarters.
        i, j = -k % 8, (4 - k) % 8
        a = [sum(x[t] * vectors[i][t] for t in RING) for x in vectors]
        b = [sum(x[t] * vectors[j][t] for t in RING) for x in vectors]
        assert a[i] == b[j] == 4 and b[i] == 0
        for d, x in enumerate(vectors):
            # The effects (R/2, A, B, R/2) on this input, in sixteenths.
            pa, pb = a[d] ** 2, b[d] ** 2
            half = a[d] * b[d]
            assert 2 * half == 16 - pa - pb
            assert 2 * a[d] == M[(d + k) % 8] and a[d] + b[d] == 4
            assert rivals[(d + k) % 8] == Counter(
                {(1, 1): half, (1, -1): pa, (-1, 1): pb, (-1, -1): half}
            )
            # Compare matrix elements on all spanning pairs, scaled by 16.
            for e, y in enumerate(vectors):
                identity = 4 * sum(x[t] * y[t] for t in RING)
                first, second = a[d] * a[e], b[d] * b[e]
                rest = identity - first - second
                selected = 4 * sum(x[t] * y[t] for t in RING if sign(t, k) == 1)
                assert 2 * selected == 2 * first + rest
                assert 2 * (identity - selected) == 2 * second + rest


def predictions():
    # A scaled preparation vector in the five-dimensional construction.
    vectors = [tuple(int((d + t) % 8 in S) for t in RING) for d in RING]
    for d, k in product(RING, repeat=2):
        assert vectors[d][k] == 1 - vectors[(d + 4) % 8][k]
        assert vectors[d][k] == vectors[(d + 1) % 8][(k - 1) % 8]
        assert vectors[d].count(1) == 4
        n = forecast(d + k)
        outcomes = Counter()
        for t in RING:
            if vectors[d][t]:
                outcomes[sign(t, k), sign(t, k + 1)] += 2
            assert sign(t, k + 4) == -sign(t, k)
            assert (sign(t, k) == sign(t, k + 1) == 1) == (t == k)
        assert outcomes == n
        # The ++ column and its diagonal permutation.
        assert n[1, 1] == 2 * vectors[d][k]
        assert vectors[5 * d % 8][(-5 * k) % 8] == ((d - k) % 8 < 4)
    rivals = []
    for r in RING:
        words = [
            tuple(rival(r + k, u, v) for k in RING)
            for u, v in product(range(1, 5), repeat=2)
        ]
        assert Counter(w[:2] for w in words) == forecast(r) + forecast(r)
        assert sum(w[0] == w[4] for w in words) == (0, 6, 8, 6)[r % 4]
        rivals.append(Counter((w[0], w[4]) for w in words))
    separate_detector(vectors, rivals)
    # At dimension five the two repeats in any allowed record are forced.
    for word in product((-1, 1), repeat=9):
        plus = [k for k in RING if word[k] == word[k + 1] == 1]
        minus = [k for k in RING if word[k] == word[k + 1] == -1]
        if len(plus) == len(minus) == 1 and (plus[0] - minus[0]) % 8 == 4:
            assert word == tuple(sign(plus[0], k) for k in range(9))


def issues(lab, row, length):
    """D counts issues to H between successive receipts from H."""
    h = lab["ids"][1]
    receipt = 3 + lab["priority"][8].index(h)
    issue = lab["near"][8].index(h)
    tape = bytes.fromhex(row["words"][8])
    starts = [i for i, entry in enumerate(tape) if entry == receipt][: length + 1]
    assert len(starts) == length + 1
    return tuple(tape[a + 1 : b].count(issue) for a, b in zip(starts, starts[1:]))


def check_run(lab, row, d):
    stock = lab["stock"][:]
    stock[6 if d >= 0 else 8] += abs(d)
    assert row["stock"] == stock and row["pulses"] == [6] * 8
    READER["replay"](lab, row, "", 64)
    length = 8 * 64 + 56
    marks, _ = READER["buyer"](lab, row, 0, length)

    def p(k, j):
        start = 64 * k + j
        delta = marks[start + 4] - marks[start]
        assert delta in (6, 7, 8)
        return 1 if delta != 7 else -1

    # Score P first. Compare pairs four blocks apart after adjacent ones.
    for k in RING:
        row_counts = Counter((p(k, j), p(k + 1, j)) for j in STARTS)
        assert row_counts == forecast(d + k)
        shifted = Counter((p(k, j), p(k + 1, j + 1)) for j in STARTS)
        assert sum(n for (a, b), n in shifted.items() if a == b) == (
            6 if (d + k) % 4 in (1, 2) else 2
        )
        assert sum(n for (_, b), n in shifted.items() if b == 1) == M[(d + k + 1) % 8]
    assert all(p(k, j) == -p(k + 4, j) for k in range(4) for j in STARTS)

    # Compare H's branch receipts and D's own issues. The first sign on
    # D and the two P signs also recover H's two C signs and both deltas.
    _, (c, delivered) = READER["buyer"](lab, row, 1, length)
    sent = issues(lab, row, length)

    def branch(book, k, j):
        i = 64 * k + j - 1
        value = 2 * sum(book[i : i + 4]) - 3
        assert value in (-1, 1)
        return value

    for k, j in product(range(9), STARTS):
        i = 64 * k + j
        assert sent[i - 1 : i + 3] == delivered[i - 1 : i + 3]
        b = branch(sent, 0, j)
        assert branch(sent, k, j) == b
        assert branch(c, k, j) == branch(c, 0, j + k) == b * p(k, j)
        assert marks[i + 4] - marks[i] == 7 + (b if p(k, j) == 1 else 0)
    for k in RING:
        triple = Counter((p(k, j), p(k + 1, j), branch(sent, k, j)) for j in STARTS)
        for (x, y), count in forecast(d + k).items():
            assert triple[x, y, 1] == triple[x, y, -1] == count // 2
    assert predicted_record(d) == Counter(
        (tuple(p(k, j) for k in range(9)), branch(sent, 0, j)) for j in STARTS
    )


def main():
    predictions()
    cases = READER["load"]("one_unit")
    assert [(c["level"], c["side"]) for c in cases] == [
        (2, 1),
        (2, 2),
        (202, 1),
        (202, 2),
    ]
    for case in cases:
        lab = next(
            x
            for x in READER["load"]("arms" + str(case["level"]))
            if x["side"] == case["side"]
            and not x["priority_reversed"]
            and not x["bias"]
        )
        assert lab["ids"] == case["ids"]
        for d in range(-3, 5):
            check_run(lab, case["rows"][f"near{d}"], d)
    print("32 releases, 256 adjacent pair tables, 1024 opposite signs at lag four")
    print(
        "P, H and D agree. Both models fit adjacent pairs. Independent switches fail."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
