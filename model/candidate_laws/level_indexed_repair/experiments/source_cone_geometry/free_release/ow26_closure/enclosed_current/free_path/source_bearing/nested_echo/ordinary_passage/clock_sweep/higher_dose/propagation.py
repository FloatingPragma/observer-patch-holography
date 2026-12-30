"""Eliminate clock origins and directional delays from the ordinary 35–18 payments."""

from collections import defaultdict
from fractions import Fraction
from functools import reduce
import gzip
import json
from math import gcd
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CONTROL = run_path(str(HERE / "check.py"))
CLOCKS = {
    "A": {35: (3, 2, 1), 18: (1, 1, 4)},
    "B": {35: (4, 2, 1), 18: (2, 1, 4)},
}


def save(rows, coefficients, constant, evidence):
    """Keep the strongest strict inequality with each normal, c.v + k > 0."""
    assert all(isinstance(item, int) for item in coefficients)
    denominator = reduce(gcd, coefficients, 0) or 1
    key = tuple(c // denominator for c in coefficients)
    constant = Fraction(constant, denominator)
    if key not in rows or constant < rows[key][0] or (
        constant == rows[key][0] and len(evidence) < len(rows[key][1])
    ):
        rows[key] = constant, evidence


def eliminate_first(rows):
    """Fourier–Motzkin elimination. Each strict lower bound must precede each upper."""
    out = {}
    low, high = [], []
    for normal, (constant, evidence) in rows.items():
        a, *rest = normal
        if a == 0:
            save(out, rest, constant, evidence)
        elif a > 0:
            low.append((a, rest, constant, evidence))
        else:
            high.append((-a, rest, constant, evidence))
    for a, ra, ka, ea in low:
        for b, rb, kb, eb in high:
            combined = [b*x + a*y for x, y in zip(ra, rb)]
            save(out, combined, b*ka + a*kb, ea | eb)
    return out


def anchor_comparisons(books, pay, receive):
    """Yield ((home,page), (credit_home,credit_index,lag)) for both ends of each order.

    The end pair corresponds to (earlier, later). Lag is None at a receipt, "x"
    at a 35→18 send and "y" at an 18→35 send. Date a send at the corresponding
    receiving credit minus lag. Paths can traverse any number of other homes.
    """
    after = defaultdict(set)
    labels = {}
    for key, tape in books.items():
        home = int(key)
        credit = 0
        for i, op in enumerate(bytes.fromhex(tape), 1):
            if i > 1:
                after[home, i-1].add((home, i))
            if home in (18, 35) and op >= 3:
                credit += 1
                labels[home, i] = (home, credit, None)
    for edge, (out_page, _) in pay.items():
        u, v, _ = edge
        in_page, credit = receive[edge]
        receipt = v, in_page
        payment = u, out_page
        after[payment].add(receipt)
        if {u, v} == {35, 18}:
            assert labels[receipt] == (v, credit, None)
            labels[payment] = (v, credit, "x" if u == 35 else "y")
    for event, start in labels.items():
        seen = set()
        stack = list(after[event])
        while stack:
            nxt = stack.pop()
            if nxt in seen:
                continue
            seen.add(nxt)
            assert event != nxt
            stack.extend(after[nxt])
            if nxt in labels:
                yield (event, start), (nxt, labels[nxt])


def clock_dates(books, weights):
    values = {}
    for home, ports in weights.items():
        value = credit = 0
        for op in bytes.fromhex(books.get(str(home), "")):
            if op >= 3:
                value += ports[op - 3]
                credit += 1
                values[home, credit] = value
    return values


def trial(label, books, pay, receive, weights):
    values = clock_dates(books, weights)
    def date(anchor):
        home, index, lag = anchor
        return (int(home == 18), -int(lag == "x"), -int(lag == "y"), values[home, index])

    rows = {}
    for (event, start), (nxt, finish) in anchor_comparisons(books, pay, receive):
        phase, x, y, k = (b - a for a, b in zip(date(start), date(finish)))
        save(rows, (phase, x, y), k, frozenset([(label, event, nxt)]))
    # A finite causal order whose dated anchors respect all strict comparisons extends
    # to dates on every intervening page. Unanchored holding durations remain free.
    return eliminate_first(rows)


def round_trip(trials):
    common = {}
    for rows in trials:
        for coefficients, (constant, evidence) in rows.items():
            save(common, coefficients, constant, evidence)
    save(common, (1, 0), 0, frozenset())
    save(common, (0, 1), 0, frozenset())
    # Substitute y = t-x. Eliminate x, retaining only the time sum t.
    substituted = {}
    for (a, b), (constant, evidence) in common.items():
        save(substituted, (a-b, b), constant, evidence)
    bounds = eliminate_first(substituted)
    invalid = (0,) in bounds and bounds[0,][0] <= 0
    lo, why_lo = bounds[1,]
    hi, why_hi = bounds.get((-1,), (None, frozenset()))
    return -lo, hi, invalid, why_lo, why_hi, bounds.get((0,))


def run():
    stock, _, roster, sink, _ = CONTROL["PREP"]["PREP"]["survey"]()
    trials = []
    for amount, path in [(1, HERE.parent / "books.json.gz"), (2, HERE / "books.json.gz")]:
        records = json.loads(gzip.decompress(path.read_bytes()))
        for name, record in sorted(records.items()):
            pay, receive = CONTROL["tickets"](record, stock, roster, sink)
            trials.append(((amount, name), record["books"], pay, receive))
    assert len(trials) == 126
    for name, weights in CLOCKS.items():
        passing, failing = [], []
        all_cuts = []
        for label, books, pay, receive in trials:
            cut = trial(label, books, pay, receive, weights)
            all_cuts.append(cut)
            lo, hi, invalid, *_ = round_trip([cut])
            if invalid or (hi is not None and lo >= hi):
                failing.append(label)
                # In each failing book, 35 sends twice between receipts 1 and 3.
                # At 18 the arrivals of those exact two payments enclose four units.
                assert all(pay[35, 18, j][0] == page for j, page in ((1, 2), (2, 6)))
                assert all(receive[35, 18, j] == pair for j, pair in ((1, (3, 2)), (2, (5, 3))))
                assert [i for i, op in enumerate(bytes.fromhex(books["35"]), 1) if op >= 3][:3] == [1, 5, 7]
                dates = clock_dates(books, weights)
                assert dates[35, 3] - dates[35, 1] == 3
                assert dates[18, 3] - dates[18, 2] == 4
            else:
                passing.append(cut)
                # Concrete symmetric delays of 1/4 each satisfy all inequalities
                # that remain after eliminating just this exposure's relative origin.
                assert all(Fraction(a + b, 4) + k > 0 for (a, b), (k, _) in cut.items())

        assert failing == [(2, "35/1"), (2, "35/2")]
        assert round_trip(all_cuts[:63])[:3] == (0, 1, False)
        assert round_trip(passing)[:3] == (0, 1, False)
        assert round_trip(all_cuts)[2]
        print(f"{name}: open round-trip interval (0,1) on all 63 one-unit purchases "
              f"and on the {len(passing)} compatible purchases together.")
        print("Two-unit cuts 35/1 and 35/2 each require the second 35→18 trip "
              "to last more than one unit longer than the first. The pooled interval is empty.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run()
