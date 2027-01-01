"""Audit elapsed phase at individual receipts between two matched reports."""

from collections import Counter
from fractions import Fraction as F
from math import gcd, lcm
from pathlib import Path
from runpy import run_path

C = run_path(str(Path(__file__).with_name("cut_clock.py")))


def intake(near, children, root, old, new, order, x):
    """Advance each child's cut when its incoming receipt is recorded at the root."""
    assert set(order) == set(near[root]) and len(order) == 3
    report = old.copy()
    start = C["phase"](near, x, report, True)
    steps = []
    for balance, v in enumerate(order, 1):
        if v in children[root]:
            # The child's next issues include any previous contribution
            # from the root. Remove that payment from transit.
            door, outward = report[root]
            report[root] = door, outward - {v}
            queue = [v]
            for u in queue:
                report[u] = new[u]
                queue.extend(children[u])
        else:
            assert v == 527
        end = (C["phase"](near, x, report, True) + balance*x[root]) % 1
        steps.append((start-end) % 1)
        start = end
    # Spending all three receipts leaves the fractional charge unchanged.
    assert report[root][1] == set()
    report[root] = new[root]
    assert report == new and start == C["phase"](near, x, new, True)
    return tuple(steps)


def paid_steps(sent, call, root, children, x):
    """Count the external receipts in each newly included subtree, in their own books."""
    incoming = sent[call[root]][2]
    totals = []
    for v in incoming:
        if v == 527:
            totals.append(x[root])
            continue
        queue = [(v, incoming[v])]
        total = F()
        for u, ticket in queue:
            intake = sent[ticket][2]
            for w in intake:
                if w not in x:
                    total += x[u]
                elif w in children[u]:
                    queue.append((w, intake[w]))
        totals.append(total)
    return tuple(totals)


def compare(row):
    arms = C["devices"](row)
    sent, calls = C["match"](row, arms[520] | arms[524])
    paired, counts = {}, {}
    for root, first in ((520, 273), (524, 275)):
        near, children = C["tree"](row, root, arms[root])
        probes = [C["weights"](children, i) for i in (first, root)]
        rates = tuple(x[first] for x in probes)
        earlier = None
        paired[root] = set()
        counts[root] = Counter()
        for t, call in enumerate(calls, 1):
            last = C["take"](root, children, sent, call)
            if earlier is not None and last is not None:
                # The intake dict retains book order, including at the
                # opposite priority. No slot date enters the reading.
                order = tuple(sent[call[root]][2])
                seen = tuple(intake(near, children, root, earlier, last, order, x)
                             for x in probes)
                paid = tuple(paid_steps(sent, call, root, children, x) for x in probes)
                assert all(sum(steps) == 1-f for steps, f in zip(paid, rates))
                assert seen == tuple(tuple(-s % 1 for s in steps) for steps in paid)
                coeff = {first: -1, 527: -3, **{u: 5 for u in children[root]-{first}}}
                predicted = tuple(tuple((coeff[v]*f) % 1 for v in order) for f in rates)
                assert seen == predicted
                counts[root][order, seen, paid] += 1
                paired[root].add(t)
            earlier = last
    return counts, paired[520] & paired[524]


def shortest_arc(values):
    """Smallest maximum circular error for a constant increment."""
    a, b, c = sorted(values)
    return (1-max(b-a, c-b, 1+a-c))/2


def best_lifts(rates, positive=False):
    """Exact minimax bound for shared positive slot lengths. See INTAKE.md."""
    period = lcm(*(f.denominator for f in rates))
    base = tuple(int(period*f) for f in rates)
    assert period > 5 and all(0 < f < 1 for f in rates) and gcd(period, *base) == 1
    # A common divisor g of lifted numerators must also divide the
    # nonzero numerator on the channel with the smallest denominator.
    shortest = min(f.denominator for f in rates)
    best = None
    g = 1
    # At g = 2*period+1 the least residues add up to g.
    while g <= (2*period+1 if best is None else best[0]*shortest//period):
        if gcd(g, period) == 1:
            slots = tuple(c*g % period for c in (-1, -3, 5))
            slack = g-sum(slots)
            if slack >= 0:
                assert slack % period == 0 and min(slots) > 0
                inverse = pow(g, -1, period)
                factors = tuple(n*inverse % period for n in base)
                nums = tuple(g*(v if positive or 2*v <= period else v-period)
                             for v in factors)
                worst = max(map(abs, nums))
                if best is None or worst < best[0]:
                    best = worst, nums, (slots[0]+slack, *slots[1:]), g
        g += 1
    worst, nums, slots, g = best
    return F(worst, period), tuple(F(n, period) for n in nums), tuple(F(q, g) for q in slots)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for row in C["rows"]():
        counts, common = compare(row)
        print(row["straight"], row["reverse"], len(common), min(common, default=None))
        for root, counter in counts.items():
            for (order, phases, paid), count in counter.items():
                print(root, order, count, phases, tuple(shortest_arc(v) for v in phases))
                print("External weights", paid)
    rates = C["B"]["rates"](5, False) + C["B"]["rates"](5, True)
    for positive in (False, True):
        for group in (rates[:2], rates[2:], rates):
            print(positive, group, best_lifts(group, positive))
