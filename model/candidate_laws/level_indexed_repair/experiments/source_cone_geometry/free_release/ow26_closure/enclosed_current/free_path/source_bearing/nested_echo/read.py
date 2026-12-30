"""Bound the two echo intervals from paid marks and independently matched notices."""

from bisect import bisect_left
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAW = next(p for p in HERE.parents if (p / "engine.py").is_file())
CLOCKS = (
    LAW
    / "experiments/outer_binding/guide_modes/opposite_attachment/last_job/reference/clock_transfer/read.py"
)
METER = run_path(str(CLOCKS))
WORK = run_path(str(HERE / "work_prediction.py"))
P, Q = 9, 18


def timing_witness(books, paired, marks, outward, inward, outer_bins, latency):
    """Assign a time to every local word, allowing a separate issue and receipt."""
    anchor = (-1, -1)
    edges = []
    for u, word in books.items():
        edges.extend(((u, i), (u, i + 1), 1) for i in range(len(word) - 1))
    for send, received in paired.items():
        delay = latency if send in (outward, inward) else 1
        edges.append((send, received, delay))
    pins = {}
    for u, period, phase in ((P, 12000, 0), (Q, 16000, 1000)):
        for j, (sent, _) in enumerate(marks[u]):
            pins[u, sent] = j * period + phase
    opening, difference = 24 * 12000 + 3000, outer_bins * 12000
    for sent, time in ((outward, opening), (inward, opening + difference)):
        pins[sent], pins[paired[sent]] = time, time + latency
    for node, time in pins.items():
        edges.extend(((anchor, node, time), (node, anchor, -time)))

    # Each edge (i,j,d) means date[j] >= date[i]+d. A consistent fixed point
    # certifies every word order, matched transmission and prescribed date.
    dates = {n: 0 for i, j, _ in edges for n in (i, j)}
    for _ in range(len(dates)):
        changed = False
        for i, j, d in edges:
            if dates[j] < dates[i] + d:
                dates[j] = dates[i] + d
                changed = True
        if not changed:
            break
    assert all(dates[j] >= dates[i] + d for i, j, d in edges)
    assert all(dates[n] - dates[anchor] == t for n, t in pins.items())
    assert all(dates[paired[n]] - dates[n] == latency for n in (outward, inward))


def measure(trial, roster, original):
    books = {int(u): bytes.fromhex(w) for u, w in trial["books"].items()}
    paired = METER["tickets"](books, roster)
    erased = defaultdict(set)
    marks, notes = {P: [], Q: []}, []
    for u in (P, Q):
        for pos, units in trial["funding"][str(u)]:
            if units == 1:
                assert u == P
                continue
            assert units in (3, 6) and (units == 3 or u == Q)
            for part in range(pos, pos + units, 3):
                assert set(books[u][part : part + 3]) == {0, 1, 2}
                for src in range(part, part + 3):
                    v, dest = paired[u, src]
                    assert src not in erased[u] and dest not in erased[v]
                    erased[u].add(src)
                    erased[v].add(dest)
                    if {u, v} == {P, Q}:
                        if units == 3:
                            marks[u].append((src, dest))
                        elif part == pos:
                            notes.append((src, dest))
    remaining = {
        u: [(i, t) for i, t in enumerate(w) if i not in erased[u]]
        for u, w in books.items()
    }
    assert {
        str(u): bytes(t for _, t in word).hex() for u, word in remaining.items() if word
    } == original
    a, d = [i for i, _ in remaining[P][:2]]
    at_a, b, c, at_d = [i for i, _ in remaining[Q][:4]]
    assert paired[P, a] == (Q, at_a) and paired[Q, at_d] == (P, d)
    at_b, at_c = [i for i, _ in remaining[35][:2]]
    assert paired[Q, b] == (35, at_b) and paired[35, at_c] == (Q, c)
    p, p_at_q = zip(*marks[P], strict=True)
    q, q_at_p = zip(*marks[Q], strict=True)
    assert [bisect_left(p, i) for i in q_at_p] == [bisect_left(p_at_q, i) for i in q]
    pre_p = [i for i in p if i < a]
    pre_q = [i for i in q_at_p if i < a]
    assert (len(pre_p), len(pre_q)) == (25, 19)
    bounds = METER["admissible_rates"](*METER["brackets"](pre_p, pre_q))
    assert bounds == (Fraction(21, 16), Fraction(23, 17))
    p_dates = [bisect_left(p, a)]
    for event, (note, received) in zip((b, c), notes, strict=True):
        previous = bisect_left(p_at_q, event) - 1
        assert p_at_q[previous] < event < note
        assert all(i in erased[Q] for i in range(event + 1, note + 1))
        assert received < p[previous + 1]
        p_dates.append(previous + 1)
    p_dates.append(bisect_left(p, d))
    q_dates = [bisect_left(q, i) for i in (at_a, b, c, at_d)]
    for latency in (0, 3000):
        timing_witness(
            books, paired, marks, (P, a), (Q, at_d), p_dates[-1] - p_dates[0], latency
        )
    return [i - p_dates[0] for i in p_dates], [i - q_dates[0] for i in q_dates], bounds


def ratio_bounds(dates, variability=Fraction(1)):
    a, b, c, d = dates
    assert a < b < c - 1 < d - 1 and variability >= 1
    # Outer duration = inner duration + the two flanks. Bound these disjoint
    # spans in units of one shortest or longest local period, allowing
    # arbitrary positions of all four events inside their recorded bins.
    flank = (b - a) + (d - c)
    inner = c - b
    low = 1 + Fraction(flank - 2, inner + 1) / variability
    high = 1 + Fraction(flank + 2, inner - 1) * variability
    return low, high


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    read = METER["load"]
    held = read(HERE.parents[1] / "held.json.gz")["202/1477"]["5/96/9"]
    training = read(HERE.parents[1] / "training.json.gz")["202/1477"]
    roster = {int(u): c for u, c in training["roster"].items()}
    runs = read(HERE / "books.json.gz")
    targets = {
        "ordinary": ([0, 4, 8, 12], [0, 3, 6, 9]),
        "inner": ([0, 4, 16, 20], [0, 3, 12, 15]),
        "outer": ([0, 4, 8, 20], [0, 3, 6, 15]),
    }
    a, b = WORK["squared_ranges"]("5/96")
    for name, (want_p, want_q) in targets.items():
        p, q, rates = measure(runs[name], roster, held)
        assert (p, q) == (want_p, want_q)
        low, high = ratio_bounds(p)
        # The proposed ratio is 1+sqrt(a/b). Compare without rounding.
        if name == "inner":
            assert high > 1 and (high - 1) ** 2 < a / b
        else:
            assert low > 1 and (low - 1) ** 2 > a / b
        variability = Fraction(117 if name == "ordinary" else 111, 100)
        slow, fast = ratio_bounds(p, variability)
        if name == "inner":
            assert (fast - 1) ** 2 < a / b
        else:
            assert (slow - 1) ** 2 > a / b
        # A send and its receipt may have different dates. On an affine clock
        # calibration outer time less the entire residence at Q bounds transit.
        upper = p[-1] + 1 - (q[-1] - 1) * rates[0]
        assert upper == (Fraction(5, 2) if name == "ordinary" else Fraction(21, 8))
        print(
            name,
            "P",
            p,
            "Q",
            q,
            "outer/inner on P",
            str(low),
            str(high),
            "residence/inner on Q",
            *[str(v) for v in ratio_bounds(q)],
            "9-18 total propagation below",
            str(upper),
            "P periods",
        )


if __name__ == "__main__":
    main()
