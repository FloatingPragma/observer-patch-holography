"""Which ten-worker real current readings lift the independently oriented residue?"""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PARTICLE = HERE.parents[4] / "experiments/particle_identification"
OPT = PARTICLE / "photon/charged_target/converted_pair"
HAND = run_path(str(OPT / "first_handoff_read.py"))
EXT, JOIN = HAND["EXT"], HAND["JOIN"]
K, J, P, E, L, R = (EXT[k] for k in ("K", "J", "P", "E", "L", "R"))


def residue(x):
    x = F(x)
    assert x.denominator == 1
    return x.numerator % 3


def audit():
    load = HAND["load"]
    releases = load(OPT / "first_handoff.json.gz")
    HAND["verify"](releases)
    at = HAND["calibration"]()
    workers = EXT["WORKERS"]
    exits = EXT["EXITS"]
    peers = EXT["peers"]
    ref = run_path(str(PARTICLE / "charge/read.py"))
    archive = load(ref["HERE"] / "books.json.gz")
    q, doors = ref["calibrate"](archive)
    assert (E, K, J) == (32674313, 32674318, 32674328)
    assert set(peers(E)) == {K, EXT["M"], 32674400}
    assert [q.get(k, 0) for k in peers(E)] == [0, 2, 1]
    assert E in doors and E not in q and K in q and J not in doors
    assert [q.get(k, 0) for k in (K, J, EXT["T"])] == [2, 0, 1]

    # The real family is affine in a = gain(L); gain(R) = 21-a.
    # The K reading is a/3, so K = 2 mod 3 forces a = 6+9n.
    first, successor = at(6), at(15)
    assert first[K] == 2 and successor[K] == 5
    assert first[J] == 6 and successor[J] == 3
    assert first[L] == 6 and successor[L] == 15
    assert first[R] == 15 and successor[R] == 6
    assert set(first) == set(workers) | exits
    for u in first:
        # An integral initial value and a multiple-of-three slope suffice for all n.
        assert residue(first[u]) == q.get(u, 0)
        assert residue(successor[u] - first[u]) == 0
    for u in workers:
        costs = doors.get(u, (0, 0, 0))
        for k, v in enumerate(peers(u)):
            inc = (costs[(k + 1) % 3] - costs[k]) % 3
            for h in (first, successor):
                assert residue(h[u] - h[v]) == inc
                assert residue(JOIN["value"](u, (0, k), h)) == costs[k]
        assert sum(first[v] for v in peers(u)) == 3 * first[u]
    assert peers(P) == (EXT["Z"], K, J)
    assert (q[EXT["Z"]] + q[K] + q.get(J, 0)) % 3 == 0
    # For n <= 0, J >= 6; for n >= 1, K >= 5, strictly increasing.
    assert (successor[K] - first[K], successor[J] - first[J]) == (3, -3)
    assert max(abs(successor[K]), abs(successor[J])) == 5
    # Nonnegative L and R require -6/9 <= n <= 15/9.
    assert range(-(6 // 9), (21 - 6) // 9 + 1) == range(2)
    # The pooled and the equal-worker alternatives fail at K.
    assert at(F(21, 2))[K] == F(7, 2) and at(12)[K] == 4
    assert (F(21, 2) - 6) % 9 and (12 - 6) % 9

    # Derive the possible zero-remnant points algebraically on all 12 measured doors.
    eligible = {}
    for u in HAND["SOURCES"]:
        for v in peers(u):
            for a in HAND["full_transfer_gains"](at, u, v):
                if (a - 6) % 9 == 0:
                    eligible[u, v] = a
    assert eligible == {(J, P): 15}
    occurrences = Counter()
    for tag, row in releases["rows"].items():
        _, _, source, payee = tag.split("/")
        u, v = int(source), int(payee)
        before, available, after = (
            JOIN["FLUX"]["priced"](row[key], (u, v))
            for key in ("before", "available", "after")
        )
        for a, h in ((6, first), (15, successor)):
            # The payer's comparison starts before its deposit. The recipient's
            # starts immediately before this payout, including when B earlier paid D.
            rem = JOIN["value"](u, after[u], h) - JOIN["value"](u, before[u], h)
            received = h[v] * (after[v][0] - available[v][0])
            assert after[v][1] == available[v][1]
            assert rem + received == h[u]
            assert residue(rem) == (q.get(u, 0) - q.get(v, 0)) % 3
            assert residue(received) == q.get(v, 0)
            if not rem:
                assert (u, v, a) == (J, P, 15) and received == 3
                occurrences[u, v] += 1
            if (u, v) == (J, P):
                assert (rem, received) == ((3, 3) if a == 6 else (0, 3))
    assert occurrences == {(J, P): 6} and len(releases["rows"]) == 72

    # Short three-grant trials have identical closing prices but different exit receipts.
    extended = load(OPT / "extended.json.gz")["settings"]
    for case in ("blank", "flight", "last"):
        kt, jt = (
            EXT["read_batch"](extended[f"{case}/{name}3"], [u] * 3)[0]
            for name, u in (("K", K), ("J", J))
        )
        assert [
            EXT["counted"](h, kt) - EXT["counted"](h, jt) for h in (first, successor)
        ] == [-12, 6]
    return len(workers), len(exits), len(releases["rows"])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    workers, exits, shots = audit()
    print(
        f"{workers} workers, {exits} exterior recipients and {shots} first payments verified."
    )
    print("a = 6+9n; K = 2+3n; J = 6-3n. Only J→P at a=15 transfers the full deposit.")
