"""Read ten workers' priced doors and the dated exterior tickets they actually bought."""

from collections import Counter
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
JOIN = run_path(str(HERE / "joined_read.py"))
load, peers = JOIN["load"], JOIN["peers"]
C, N, T, M, Z, D, W, P = (JOIN[k] for k in "CNTMZDWP")
K, J = 32674318, 32674328
A, B, E, V, X = (JOIN[k] for k in "ABEVX")
L, R, G = 32674315, 32674335, 32674307
WORKERS = (C, N, T, M, Z, D, W, P, K, J)
EXITS = {v for u in WORKERS for v in peers(u) if v not in WORKERS}
GROUPS = ((A,), (X,), (E, V), (L, R))
REFERENCES = {T: 1, Z: 1, C: 0, N: 0}
FULL_TURNS = {"C": C, "N": N, "Z": Z, "P": P, "K": K, "J": J}
DOSE = 84


def read_batch(row, dose):
    assert set(row) == {"opening", "final", "internal", "exits"}
    assert set(map(int, row["exits"])) == EXITS
    assert set(map(int, row["internal"])) == set(WORKERS)
    before, after = (
        JOIN["FLUX"]["priced"](row[s], WORKERS) for s in ("opening", "final")
    )
    received, issued = Counter(), Counter()

    # An intake slot is ordered against all working neighbours on the sphere,
    # including sites not permitted to issue in this experiment.
    def payer(u, receipt):
        found = [
            v
            for v in peers(u)
            if v in WORKERS and JOIN["J"]["COLD"]["from_payer"](v, u) == receipt
        ]
        assert len(found) == 1
        return found[0]

    for u in WORKERS:
        stock, door = before[u]
        assert stock == 1
        stock += dose.count(u)
        for word in bytes.fromhex(row["internal"][str(u)]):
            if word < 3:
                assert stock >= 2 and door == word
                issued[u, peers(u)[door]] += 1
                stock -= 1
                door = (door + 1) % 3
            else:
                received[payer(u, word), u] += 1
                stock += 1
        assert stock == 1 and after[u] == (stock, door)
    counts = Counter()
    for v in EXITS:
        for receipt in bytes.fromhex(row["exits"][str(v)]):
            received[payer(v, receipt), v] += 1
            counts[v] += 1
    assert issued == received and counts.total() == len(dose)
    return counts, issued


def counted(weights, tally):
    return sum(weights[v] * n for v, n in tally.items())


def check_turns(rows, measurements):
    for name, u in FULL_TURNS.items():
        first, other = name + "3", name + "three"
        totals, edges = measurements[first]
        other_totals, other_edges = measurements[other]
        assert rows[first]["final"] == rows[other]["final"]
        assert edges == other_edges + Counter({(u, v): 1 for v in peers(u)})
        outside = [v for v in peers(u) if v in EXITS]
        assert totals == other_totals + Counter(outside)
        if not outside:
            assert rows[first]["exits"] == rows[other]["exits"]
        else:
            assert len(outside) == 2 and name in ("K", "J")
            for v in EXITS:
                extra = Counter()
                if v in outside:
                    extra[JOIN["J"]["COLD"]["from_payer"](u, v)] = 1
                actual = Counter(bytes.fromhex(rows[first]["exits"][str(v)]))
                common = Counter(bytes.fromhex(rows[other]["exits"][str(v)]))
                assert actual == common + extra
    # These controls both fund only P. The direct exterior receipts are
    # present in the real three-grant arm at K or J, not in either P control.
    assert rows["Kthree"] == rows["Jthree"]
    assert rows["K3"]["final"] == rows["J3"]["final"]
    ck, ek = measurements["K3"]
    cj, ej = measurements["J3"]
    assert ck + Counter((R, G)) == cj + Counter((L, E))
    assert ek + Counter((J, v) for v in peers(J)) == ej + Counter(
        (K, v) for v in peers(K)
    )


def read(data):
    assert set(data) == {"settings"}
    assert (
        peers(P) == (Z, K, J)
        and set(peers(K)) == {P, L, E}
        and set(peers(J)) == {P, R, G}
    )
    assert G in peers(W) and E in peers(M)
    jobs = {str(u): [u] * DOSE for u in WORKERS}
    for name, u in FULL_TURNS.items():
        jobs[name + "3"] = [u] * 3
        jobs[name + "three"] = [v for v in peers(u) if v in WORKERS]
    cases = ("blank", "flight", "last")
    assert set(data["settings"]) == {f"{c}/{name}" for c in cases for name in jobs}
    summary = None
    for case in cases:
        rows = {n: data["settings"][f"{case}/{n}"] for n in jobs}
        measurements = {}
        for n, dose in jobs.items():
            assert rows[n]["opening"] == rows[str(T)]["opening"]
            measurements[n] = read_batch(rows[n], dose)
            if n.isnumeric():
                assert rows[n]["opening"] == rows[n]["final"]
        independent = [
            [sum(measurements[str(u)][0][v] for v in group) for group in GROUPS]
            for u in REFERENCES
        ]
        gains, det = JOIN["solve"](independent, [DOSE * q for q in REFERENCES.values()])
        assert det / Fraction(DOSE**4) == -Fraction(1, 441)
        assert tuple(gains) == (3, -3, -3, Fraction(21, 2))
        boundary = dict.fromkeys(EXITS, 0)
        for group, g in zip(GROUPS, gains, strict=True):
            boundary.update(dict.fromkeys(group, g))

        def readings(scales):
            return {
                u: Fraction(counted(scales, measurements[str(u)][0]), DOSE)
                for u in WORKERS
            }

        expected = REFERENCES | {D: -1, M: -2, W: 0, P: 3}
        measured = readings(boundary)
        assert measured == expected | {K: Fraction(7, 2), J: Fraction(9, 2)}
        for u in (T, Z, C, N, P, M, D, W):
            counts = measurements[str(u)][0]
            assert counts[L] == counts[R]
        assert measured[K] + measured[J] == 8
        assert boundary[L] + boundary[R] == 21
        assert max(abs(measured[K]), abs(measured[J])) >= 4
        check_turns(rows, measurements)
        ck, cj = (measurements[k][0] for k in ("K3", "J3"))
        assert (
            counted(boundary, ck) - counted(boundary, cj)
            == 3 * (measured[K] - measured[J])
            == -3
        )

        # Replay the *same* paid books with different gains on the two
        # formerly pooled outlets. The gain choice is a readout calibration.
        for outer_gain in (0, 12, 21):
            alternate = boundary | {L: outer_gain, R: 21 - outer_gain}
            sharp = readings(alternate)
            k_gain = Fraction(outer_gain, 3)
            assert sharp == expected | {K: k_gain, J: 8 - k_gain}
            assert counted(alternate, ck) - counted(alternate, cj) == 3 * (
                sharp[K] - sharp[J]
            )
        weights = boundary | measured
        for u in WORKERS:
            assert 3 * weights[u] == sum(weights[v] for v in peers(u))
            for i, v in enumerate(peers(u)):
                assert (
                    JOIN["value"](u, (2, i), weights)
                    == JOIN["value"](u, (1, (i + 1) % 3), weights) + weights[v]
                )
        for n, dose in jobs.items():
            before, after = (
                JOIN["FLUX"]["priced"](rows[n][s], WORKERS)
                for s in ("opening", "final")
            )
            stored = sum(
                JOIN["value"](u, after[u], weights)
                - JOIN["value"](u, before[u], weights)
                for u in WORKERS
            )
            assert stored + counted(boundary, measurements[n][0]) == sum(
                weights[u] for u in dose
            )
        batches = {u: measurements[str(u)] for u in WORKERS}
        if summary is not None:
            assert batches == summary
        summary = batches


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    read(load(HERE / "extended.json.gz"))
    print(
        "66 exposures verified. The four 84-grant standards fit outlet gains 3, −3, −3, 21/2; P, K, J read 3, 7/2, 9/2."
    )
    print(
        "The short K/J comparison costs three grants on either arm: same final worker holdings and doors, two distinct exterior tickets, difference −3."
    )
    print(
        "Giving the two outer outlets gains 12 and 9 on the same books preserves the four standards and gives K=J=4; the fixed sum is 8."
    )
