"""Match funded turns to bilateral tickets and date each return from the two books."""

from bisect import bisect_left
from collections import defaultdict
from fractions import Fraction
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
P, Q = 195, 240


def load(path):
    raw = path.read_bytes()
    return json.loads(gzip.decompress(raw) if path.suffix == ".gz" else raw)


def tickets(books, chart):
    issues, receipts = defaultdict(list), defaultdict(list)
    for u, tape in books.items():
        for pos, tag in enumerate(tape):
            if tag < 3:
                issues[u, chart[u][0][tag]].append(pos)
            else:
                assert tag < 6
                receipts[chart[u][1][tag - 3], u].append(pos)
    assert issues.keys() == receipts.keys()
    paired = {}
    for (u, v), sends in issues.items():
        for src, dst in zip(sends, receipts[u, v], strict=True):
            paired[u, src] = (v, dst)
    return paired


def brackets(local, distant):
    lower, upper = {}, {}
    for j, mark in enumerate(distant):
        i = bisect_left(local, mark) - 1
        if i >= 0:
            lower[j] = i
        if i < len(local) - 1:
            upper[j] = i + 1
    return lower, upper


def admissible_rates(lower, upper):
    # In P periods a Q mark has date a+b*j. Every observed lower/upper pair
    # bounds b after eliminating the unknown phase a.
    lower_rates, upper_rates = [], []
    for j, lo in lower.items():
        for k, hi in upper.items():
            if k == j:
                if lo >= hi:
                    return ()
            else:
                rate = Fraction(hi - lo, k - j)
                (upper_rates if k > j else lower_rates).append(rate)
    lo, hi = max(lower_rates), min(upper_rates)
    return (lo, hi) if lo < hi else ()


def held_bins(local_bin, opening_p, opening_q):
    lower, upper = brackets(opening_p, opening_q)
    allowed = []
    min_rate, _ = admissible_rates(lower, upper)
    assert min_rate > 0 and lower[0] >= 0
    # Q_0 follows P_0; beyond this index even the earliest Q_j is too late.
    last_possible = int((local_bin + 1) / min_rate)
    for j in range(len(opening_q) - 1, last_possible + 1):
        # The unseen event fits in both (P_i, P_{i+1}) and (Q_j,Q_{j+1})
        # precisely when Q_j < P_{i+1} and Q_{j+1} > P_i.
        trial_lower = lower | {j + 1: max(lower.get(j + 1, -1), local_bin)}
        trial_upper = upper | {j: min(upper.get(j, local_bin + 1), local_bin + 1)}
        if admissible_rates(trial_lower, trial_upper):
            allowed.append(j - len(opening_q) + 1)
        elif allowed:
            break
    assert allowed
    return tuple(allowed)


def elapsed_ratio(science, reference):
    # All durations start at the same first return in (0,1). Extremal ratios
    # occur at box corners since the denominator remains positive.
    corners = [
        Fraction(s - start, r - start)
        for start in (0, 1)
        for s in (science, science + 1)
        for r in (reference, reference + 1)
    ]
    return min(corners), max(corners)


def verify(run, original, chart):
    books = {int(u): bytes.fromhex(word) for u, word in run["receipts"].items()}
    paired = tickets(books, chart)
    erased = defaultdict(set)
    pmarks, qmarks, notices = [], [], []
    for u in (P, Q):
        for pos, units in run["funding"][str(u)]:
            if units == 1:
                assert u == Q and books[u][pos - 1] == 3 + chart[Q][1].index(P)
                continue
            assert units in (3, 6) and (units == 3 or u == P)
            for chunk in range(pos, pos + units, 3):
                assert set(books[u][chunk : chunk + 3]) == {0, 1, 2}
                for send in range(chunk, chunk + 3):
                    v, arrival = paired[u, send]
                    assert send not in erased[u] and arrival not in erased[v]
                    erased[u].add(send)
                    erased[v].add(arrival)
                    if {u, v} == {P, Q}:
                        if units == 3:
                            (pmarks if u == P else qmarks).append((send, arrival))
                        elif chunk == pos:
                            notices.append((send, arrival))
    cleaned = {
        u: bytes(w for i, w in enumerate(t) if i not in erased[u])
        for u, t in books.items()
    }
    assert {str(u): t.hex() for u, t in cleaned.items() if t} == original

    # Each person can order all P and Q marks in their own journal. A Q issue
    # before a P issue on both sides means that its receipt precedes the P issue.
    local, at_partner = zip(*pmarks, strict=True)
    remote, at_buyer = zip(*qmarks, strict=True)
    assert [bisect_left(local, i) for i in at_buyer] == [
        bisect_left(at_partner, i) for i in remote
    ]
    starts = [i for i, tag in enumerate(books[P]) if i not in erased[P] and tag < 3]
    first_send = starts[0]
    opening_p = [i for i in local if i < first_send]
    opening_q = [i for i in at_buyer if i < first_send]
    assert (len(opening_p), len(opening_q)) == (25, 19)
    rates = admissible_rates(*brackets(opening_p, opening_q))
    assert rates[0] < Fraction(4, 3) < rates[1]
    complete_rates = admissible_rates(*brackets(local, at_buyer))
    assert complete_rates[0] < Fraction(4, 3) < complete_rates[1]
    assert rates[0] <= complete_rates[0] <= complete_rates[1] <= rates[1]
    arrivals = [
        (i, chart[P][1][tag - 3])
        for i, tag in enumerate(books[P])
        if i not in erased[P] and tag >= 3
    ]
    counts, transfer = {}, {}
    for (event, payer), (send, received) in zip(arrivals, notices, strict=True):
        assert event < send
        assert all(j in erased[P] for j in range(event + 1, send + 1))
        n = bisect_left(local, event) - 1
        j = bisect_left(at_buyer, event) - 1
        assert local[n] < event < local[n + 1]
        assert at_buyer[j] < event < send and received < remote[j + 1]
        counts[payer] = (n - len(opening_p) + 1, j - len(opening_q) + 1)
        transfer[payer] = held_bins(n, opening_p, opening_q)
        assert counts[payer][1] in transfer[payer]
    assert counts[Q] == (0, 0) and len(counts) == 3
    return counts, transfer, rates, complete_rates


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    common = load(HERE.parent / "common.json")
    previous = load(HERE.parents[1] / "level202.json.gz")
    chart = {int(u): c[:2] for u, c in previous["chart"].items()}
    chart.update({int(u): c for u, c in common["chart"].items()})
    runs = load(HERE / "books.json.gz")
    for dose in ("354", "355"):
        for hold in ("neither", "reference", "science"):
            sci = (60 if dose == "354" else 44) + 18 * (hold == "science")
            ref = 50 + 18 * (hold == "reference")
            order = "pilotFirst" if ref < sci else "scienceFirst"
            original = common["cases"][dose]["arms"][order]
            counts, transfer, opening, full = verify(runs[dose][hold], original, chart)
            for payer, length in ((242, sci), (152, ref)):
                assert counts[payer] == ((length - 1) // 3, (length - 1) // 4)
            print(dose, hold, "science", counts[242], "reference", counts[152])
            if hold == "neither":
                print("Pre-release transfer allows Q:", transfer[242], transfer[152])
                print(
                    "Science/reference duration bounds on P and Q:",
                    [
                        tuple(map(str, elapsed_ratio(s, r)))
                        for s, r in zip(counts[242], counts[152], strict=True)
                    ],
                )
    print("Q/P period bounds from pre-release marks:", *map(str, opening))
    print("Q/P period bounds from all marks:", *map(str, full))


if __name__ == "__main__":
    main()
