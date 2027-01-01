"""What can two local rhythms and the causal order establish about time?"""

from fractions import Fraction
from itertools import product
from math import gcd
from pathlib import Path
from runpy import run_path

ECHOES = (Path(__file__).parent / "experiments" / "source_cone_geometry" / "arrivals"
          / "reciprocity" / "replies" / "pulses" / "echoes")


def test_sharp_local_agreement_and_repeat_limit():
    c = run_path(str(ECHOES / "read.py"))
    for p, q in (*product(range(1, 13), repeat=2), (8, 21), (3, 55)):
        d = gcd(p, q)
        assert c["connections"](p, q, p+q-d) == d
        assert c["connections"](p, q, p+q-d-1) == d+1
        templates = {0: (1,)+(0,)*(p-1), 1: (1,)+(0,)*(q-1)}
        positions = c["table"](templates)
        period = p*q//d
        assert len(positions) == period
        origin = p*q
        streams = {v: w*(2*origin+2) for v, w in templates.items()}
        for k in range(period+1):
            assert c["read"](streams, templates, origin-1+k, positions) == k % period


def test_two_books_and_two_kinds_of_supply_failure():
    c = run_path(str(ECHOES / "read.py"))
    assert c["check"]() == {
        ("full", (8, 21), True): 24, ("traffic", (8, 21), True): 24,
        ("loss", (0, 21), False): 4,
        (197, None, (8, 21), True): 24, (774, None, (3, 55), True): 24,
        (197, 32, (8, 21), True): 8, (774, 32, (3, 55), True): 8,
        (197, 214, (8, 0), False): 4, (774, 214, (3, 55), True): 4,
    }


def test_direct_and_detoured_returns_and_shifted_reconstruction():
    scores = run_path(str(ECHOES / "route.py"))["check"]()
    assert scores["shared_arrivals"] == 72
    for name, count, away, home, waits, length, shifted, late in [
        ("full_direct", 4800, 0, 0, 0, 0, 0, 0),
        ("full_detour", 14400, 0, 0, 0, 5812, 0, 0),
        ("cut_direct", 1600, 72, 140, 140, 140, 280, 280),
        ("cut_detour", 4800, 196, 356, 432, 2218, 856, 688),
    ]:
        assert scores[name] == count
        assert scores[name+"_away_miss"] == away
        assert scores[name+"_return_miss"] == home
        assert scores[name+"_wait_miss"] == waits
        assert scores[name+"_length_miss"] == length
        assert scores[name+"_shift_miss"] == shifted
        assert scores[name+"_shift_return_miss"] == late
    assert scores["full_direct_times", 7] == 4800
    assert scores["cut_direct_times", 8] == 140
    assert scores["cut_detour_times", 15] == 2


def test_exact_order_bounds_and_change_of_units():
    b = run_path(str(ECHOES / "bounds.py"))
    regular = Fraction(29, 30), Fraction(30, 29)
    late = Fraction(202, 209), Fraction(30, 29)
    assert b["check"]() == {
        (None, regular, (-4, 3)): 24, (32, regular, (-4, 3)): 4,
        (32, late, (-4, 3)): 4,
    }
    # Exchanging observers must reciprocate the period ratio.
    lower = [(0, 4), (206, 210)]
    upper = [(4, 1), (210, 207)]
    assert b["interval"](lower, upper) == late
    assert b["interval"]([(j, i) for i, j in upper], [(j, i) for i, j in lower]) == (
        1/late[1], 1/late[0])


def test_shortest_balanced_walks_and_residuals():
    from collections import Counter

    lab = run_path(str(ECHOES / "loops.py"))
    x, y = lab["X"], lab["Y"]

    def counts(w):
        nodes = Counter(w[:-1])
        edges = Counter(tuple(sorted(pair)) for pair in zip(w, w[1:]))
        return tuple(nodes[i] for i in range(6)), tuple(
            edges[tuple(sorted((i, (i+1) % 6)))] for i in range(6))

    assert counts(x)[0] == counts(y)[0]
    assert tuple(a-b for a, b in zip(counts(x)[1], counts(y)[1])) == (-1, 1)*3
    for length in range(2, 10, 2):
        found = {}
        for moves in product((-1, 1), repeat=length):
            walk = [0]
            for move in moves:
                walk.append((walk[-1]+move) % 6)
            if walk[-1] == 0:
                sites, links = counts(walk)
                assert found.setdefault(sites, links) == links

    scores = lab["check"]()
    for reader, alternate, direction, shifted, times in [
        (197, 2800, 1608, 6818, (5206, 3590, 804)),
        (774, 708, 516, 1288, (8840, 760, 0)),
    ]:
        detail = scores[reader]
        assert detail["trials"] == 3200
        assert detail["varying"] == detail["varying_direction"] == 32
        assert detail["alternating"] == detail["lost_skip"] == alternate
        assert detail["directional"] == direction
        assert detail["shifted"] == shifted
        assert tuple(detail.get(("duration", i), 0) for i in (5, 6, 7)) == times


def test_uniform_steps_and_unequal_phases():
    w = run_path(str(ECHOES / "winding.py"))
    b = Fraction(431, 165)/Fraction(433, 168)
    assert w["check"]() == [b]*4
    assert [n-(n-7)*b for n in (526, 527)] == [Fraction(x, 23815) for x in (106, -215)]
    p = run_path(str(ECHOES / "phases.py"))
    assert p["check"]() == [(425, 426, 138), (425, 422, 136), (425, 418, 134)]*2
    assert p["slack"](*p["dates"](715)) == 1
    assert p["slack"](*p["dates"](716)) <= 0
    for a, d, e in [(215, 214, Fraction(1, 143)), (213, 212, Fraction(7, 425))]:
        assert (431-e)/(433+e) == Fraction(d, a) < Fraction(431, 433)


def test_modular_reference_distance_and_unmeasured_half_step():
    result = run_path(str(ECHOES / "modular.py"))["check"]()
    assert result[168][0] == (156340, 75)
    assert result[165][0] == (154349, 74)
    first, second = result[168][1]
    assert 0.810593 < first < 0.810594
    assert 0.000070 < second < 0.000071
    first, second = result[165][1]
    assert abs(first-1/165**2) < 1e-12
    assert abs(second-1) < 1e-12


def test_hidden_positions_and_logarithm_branches():
    from cmath import exp
    from math import pi

    lab = run_path(str(ECHOES / "stride.py"))
    assert lab["check"]() == {
        (197, 2): {("period", 84): 6, "unmatched": 1180, "omitted": 1180},
        (774, 2): {("period", 165): 6, "omitted": 1180, "first": 1180, "retained": 1180},
        (774, 4): {("period", 165): 6, "omitted": 780, "first": 260, "retained": 260},
    }
    n = 165
    for m in (2, 4):
        shift = pow(m, -1, n)
        exact = [m*((shift*a) % n) for a in range(n)]
        assert all(index % n == a for a, index in enumerate(exact))
        assert max(exact)-min(exact) == m*(n-1)
        for indices, p in ((range(n), 1/n**2), (exact, 1)):
            amp = sum(exp(2j*pi*(z-m*shift*a)/(m*n)) for a, z in enumerate(indices))/n
            assert abs(abs(amp)**2-p) < 1e-12


def test_enclosed_proper_time_and_alternative_geometries():
    g = run_path(str(ECHOES / "geometry.py"))
    assert g["check"]() == ([31332]*4+[40292]*2, Fraction(3, 68), Fraction(7, 67),
                            Fraction(7771, 1155))
    # Check every coefficient of the excess sum independently by adding
    # almost the whole cycle to each phase in turn.
    for j in range(168):
        gaps = [1]*168
        gaps[j] += 433-168
        assert sum(g["excess"](716, gaps)) == 3+gaps[44]
        assert sum(g["excess"](720, gaps)) == 7+gaps[48]+gaps[49]
    for i, u in enumerate(g["SPINE"]):
        for k, v in enumerate(g["SPINE"]):
            if k == i:
                continue
            h = abs(k-i)
            for offset in range(-5, 6):
                dt = 2*offset+v % 2-u % 2
                assert (dt >= h) == (7*dt > 6*h)


def test_static_lapse_and_inertial_motion_limits():
    import gzip
    import json
    from math import acosh

    g = run_path(str(ECHOES / "geometry.py"))
    for row in json.loads(gzip.decompress((ECHOES / "phases.json.gz").read_bytes())):
        a, b = g["receipt_limits"](row)
        # Compare every lower origin bound to every upper one directly.
        low, high = Fraction(0), Fraction(2)
        for i in range(717):
            for j in range(718):
                x, y = a[j+3]-a[i], b[j]-b[i+4]
                if x > 0 and y*low.denominator > x*low.numerator:
                    low = Fraction(y, x)
                elif x < 0 and y*high.denominator > x*high.numerator:
                    high = Fraction(y, x)
                elif not x:
                    assert y < 0
        assert (low, high) == (Fraction(1746, 1739), Fraction(1846, 1805))
    b_rate = Fraction(431, 165)/Fraction(433, 168)
    for lower, printed in ((Fraction(1746, 1739), 17939), (713*b_rate/720, 17025),
                           (Fraction(213*431, 212*433), 2469)):
        assert printed < 200000*acosh(lower) < printed+1


def test_integrated_signals_and_static_ranges():
    lab = run_path(str(ECHOES / "trains.py"))
    assert lab["check"]() == [
        ((832, 793, 520), 2155, Fraction(8357, 10), i < 7) for i in range(8)
    ] + [((832, 792, 520), 2155, Fraction(4178, 5), False)]
    assert Fraction(2155*168, 433)-Fraction(8357, 10) == Fraction(1819, 4330)
    regular, uneven = run_path(str(ECHOES / "spacing.py"))["check"]()
    # Independent first arrivals from the spine. The two issues are the
    # third and second respectively in their payers' triples.
    assert regular[197][198] == Fraction(1, 2)+Fraction(4, 11)+Fraction(2, 1000)
    assert regular[774][769] == Fraction(37, 100)+Fraction(4, 11)+Fraction(1, 1000)
    assert uneven[197][198] == Fraction(872, 1000)
    assert uneven[774][769] == Fraction(621, 1000)
    assert Fraction(1, 4)+2*Fraction(5, 14) == Fraction(27, 28) > Fraction(8, 9)


def test_delay_limits_by_eliminating_unknown_pulse_origins():
    """Use the actual orders with no widths, coprimality or fitted phases."""
    from itertools import combinations, permutations

    lab = run_path(str(ECHOES / "trains.py"))
    rows = lab["rows"]()
    for u, spans in ((197, {198: 0, 220: Fraction(19, 20), 770: Fraction(4, 5)}),
                     (774, {769: 0, 771: Fraction(1, 2), 773: Fraction(5, 4)})):
        for exposures in ([rows[0]], [rows[1]], rows):
            # Each edge bounds the difference of two free pulse origins
            # strictly by cost + flag * D. Origin 0 stands for the gap marks.
            costs = {}

            def tighten(v, w, cost, flag):
                if (v, w) not in costs or cost < costs[v, w][0]:
                    costs[v, w] = (cost, flag)

            for row in exposures:
                assert lab["widths"](lab["predict"](row, u)[0]) == spans
                seen = dict.fromkeys(spans, 0)
                for i, gap in enumerate(lab["appointments"](row, u)[1][lab["ZERO"]:]):
                    z = {v: seen[v]/lab["RATES"][u][v]-i for v in gap}
                    for v in gap:
                        tighten(v, 0, 1-z[v], 0)
                        tighten(0, v, z[v], 1)
                        seen[v] += 1
                    for v, w in combinations(gap, 2):
                        tighten(v, w, z[w]-z[v], 1)
            limits = []
            for n in range(2, 5):
                for cycle in permutations((0, *spans), n):
                    edges = list(zip(cycle, cycle[1:]+cycle[:1]))
                    if all(edge in costs for edge in edges):
                        c, count = zip(*(costs[edge] for edge in edges))
                        limits.append(-sum(c)/sum(count))
            assert max(limits) == Fraction(7 if len(exposures) == 2 else 3, 8)


def test_three_direction_time_limit_and_clock_uncertainty():
    lab = run_path(str(ECHOES / "bearings.py"))
    planar, required, tilted = lab["check"]()
    assert required == Fraction(2155*168, 433)**2
    assert planar == Fraction(209384599, 300) and tilted == planar*Fraction(256, 255)
    assert planar < required < planar*Fraction(1000, 999)**2 < tilted
    # In the planar example the three directions sum to zero. Reconstruct
    # the time and both spatial components at the upper corner directly.
    u, v, w = top = [hi for _, hi in lab["bands"]((832, 793, 520))]
    time = sum(top)/3
    assert planar == time**2-(time-u)**2-(w-v)**2/3
    # Positive signal weights give the supporting plane at that corner.
    assert min(sum(top)-2*y for y in top) > 0
    # The maximum need not be at a corner. Here the last projection can
    # lie in the interior at y2=(y0+y1)/2.
    for i in range(3):
        gram = (Fraction(2), Fraction(1), Fraction(1))
        limits = ((7, 9), (6, 8), (8, 10))
        g = gram[i:]+gram[:i]
        bounds = limits[i:]+limits[:i]
        assert lab["ceiling"](g, bounds) == 72
        assert max(lab["chord"](g, y) for y in product(*bounds)) < 72


def test_receipt_prediction_and_tag_control():
    from math import isclose

    lab = run_path(str(ECHOES / "credits.py"))
    got = lab["check"]()
    for reverse in (False, True):
        for u, c, length, changes, ratio, probability in [
            (197, 433, 53, 497, 20, 0.40230405985250556),
            (774, 431, 124, 490, Fraction(52, 3), 0.8542225838808659),
        ]:
            entry = next(r for r in got if r[:2] == (reverse, u))
            assert entry[2:8] == (c, length, 1720, changes, changes-1+reverse, ratio)
            assert isclose(entry[8], probability, rel_tol=0, abs_tol=1e-10)


def test_lag_bound_independent_of_phase_lookups():
    """Reconstruct the masks from raw slot positions and intersect all slot matches."""
    lab = run_path(str(ECHOES / "credits.py"))
    for row in lab["T"]["rows"]():
        for u, c in ((197, 433), (774, 431)):
            raw = bytes.fromhex(row["words"][str(u)])
            slots = [b % 8 for b in raw if b % 8 >= 3][-2620:]
            masks = [sum(1 << i for i, x in enumerate(slots) if x == r) for r in (3, 4)]
            for dial, d in ((False, c), (True, 3*c)):
                ties = []
                for lag in range(1, 2*d):
                    if dial and lag % 3:
                        continue
                    top = (1 << (len(slots)-lag))-1
                    if all((m ^ (m >> lag)) & top == 0 for m in masks):
                        ties.append(lag)
                assert ties == [d]
    # Two perfect copies are not sufficient for the doubling test in general.
    assert 5 not in lab["distinguishing_lags"]((0, 1, 0)*2, 3, False)


def test_modular_credit_construction():
    from cmath import exp
    from math import log, pi

    lab = run_path(str(ECHOES / "credits.py"))
    delta = 2*pi/(3*log(3))
    for c, ratio in ((433, 20), (431, 52/3)):
        for size in (3, c):
            weights = [3**(3*a/size) for a in range(size)]
            for a, weight in enumerate(weights):
                assert abs(exp(1j*delta*log(weight))-exp(2j*pi*a/size)) < 1e-12
        z = exp(1j*delta*log(ratio))**(3*c)
        u = 197 if c == 433 else 774
        cycle, _, _ = lab["read"](lab["payers"](lab["T"]["rows"]()[0], u))
        predicted = lab["extension"](cycle)
        assert abs(abs((1+z)/2)**2-predicted[1]) < 1e-10


def test_branch_forecasts_and_control():
    reader = run_path(str(ECHOES / "branches.py"))
    for row in reader["rows"]():
        pairs, errors, strengths = reader["check"](row)
        assert pairs == ([(48, 453), (144, 357)] if row["straight"]
                         else [(5136, 0), (15408, 0)])
        assert errors == (0, 0, 0, 0)
        assert min(strengths) > 16


def test_branch_lines_from_direct_issue_cuts():
    """Use whole words and polynomial reduction instead of floating-point phases."""
    reader = run_path(str(ECHOES / "branches.py"))
    for row in reader["rows"]():
        lines = reader["signals"](row)
        for i, (u, source) in enumerate(((527, 520), (527, 524), (520, 273), (524, 275))):
            near, order = row["contacts"][str(u)]
            word = bytes.fromhex(row["words"][str(u)])
            sent = [k for k, b in enumerate(word) if b % 8 < 3]
            received = [k for k, b in enumerate(word)
                        if b % 8 >= 3 and order[b % 8-3] == source]
            if u == 527:
                ends = sent[::3][:990]
                starts = [0]+[k+3 for k in ends[:-1]]
            else:
                from bisect import bisect_left
                links = [k for k, b in enumerate(word)
                         if b % 8 >= 3 and order[b % 8-3] == 527][:990]
                cuts = [bisect_left(sent, pay) for pay in links]
                starts = [sent[k-1]+1 if k else 0 for k in cuts]
                ends = [sent[k] for k in cuts]
            bits = [int(not any(lo <= k < hi for k in received)) for lo, hi in zip(starts, ends)]
            assert bits == lines[i]
            period = 321 if i % 2 and not row["straight"] else 144
            at = bits[440-period:440]
            assert bits[440:940] == (at*4)[:500]
            if period == 321:
                # A vanishing sum of primitive 107th roots has coefficient
                # total divisible by 107 (the degree-106 cyclotomic polynomial).
                assert sum(at) in (48, 123) and sum(at) % 107
            else:
                # Phi_48 and Phi_144 have the form X^(2s) - X^s + 1.
                step = 8 if i < 2 else 24
                assert sum(at) == (21 if i < 2 else 55)
                coefficients = at.copy()
                for j in reversed(range(2*step, period)):
                    coefficients[j-step] += coefficients[j]
                    coefficients[j-2*step] -= coefficients[j]
                assert any(coefficients[:2*step])


def test_branch_rates_from_balance():
    lab = run_path(str(ECHOES / "branches.py"))
    for d in range(2, 20):
        for branches in (False, True):
            first, second = lab["rates"](d, branches)
            # Propagate from the near end to the far end, including each
            # branch explicitly and verifying the zero exterior value.
            assert second == 3*first-1
            prev, curr = Fraction(1), first
            for i in range(1, d+1):
                leaf = curr/3 if i > 1 and i % 2 and branches else 0
                assert 0 < curr < prev
                prev, curr = curr, 3*curr-prev-leaf
            assert curr == 0


def test_common_continuous_time_bound():
    from math import prod
    lab = run_path(str(ECHOES / "sensitivity.py"))
    f = lab["lines"](5)
    assert f == (Fraction(7, 48), Fraction(16, 107), Fraction(55, 144), Fraction(41, 107))
    for group, period, least, turns in (
        (f[:2], 5136, Fraction(64, 1150825), (39, 40)),
        (f[2:], 15408, Fraction(361, 69490441), (1, 1)),
        (f, 15408, Fraction(373932, 39923933), (5, 5, 13, 13)),
    ):
        p, (q, t, k) = lab["sensitivity"](group)
        assert (p, q, k) == (period, least, turns)
        assert sum(a*(t*a-b) for a, b in zip(group, k)) == 0
        assert sum((t*a-round(t*a))**2 for a in group) == q
    # Change only integer turns. The new zero is inside the comparison range.
    period = 15408
    offset = Fraction(period, 101)
    assert Fraction(1, 2) < offset < 500
    lifts = tuple(a+(-int(a*period)*pow(period, -1, 101)) % 101 for a in f)
    assert prod((x*offset).denominator for x in lifts) == 1
    assert all((x-y).denominator == 1 for x, y in zip(lifts, f))


def test_synchronized_phases_with_missing_payments():
    lab = run_path(str(ECHOES / "cut_clock.py"))
    for row in lab["rows"]():
        read, rates = lab["reports"](row)
        summary = lab["check"](read, rates)
        four = lab["short_clock"](read, rates)
        three = lab["short_clock"](read, rates, 3)
        if row["straight"]:
            assert summary == ((212, 343, 344, 91), (103, 2106, 0, 288, 107, 107))
            assert four == {"wrong": 500}
            assert three == {"wrong": 482, "refused": 18}
        else:
            assert summary == ((275, 280, 251, 184), (103, 2050, 0, 388, 146, 0))
            assert four == {"correct": 500}
            assert three == {"correct": 481, "refused": 19}
        # Verify the increments against the frequency from the exterior
        # receiver's word, including cases before the reference.
        signals = lab["B"]["signals"](row)
        for k, book in enumerate(read.values()):
            for j in (0, 1):
                line = signals[k+2*(1-j)]
                f = rates[2*k+j]
                p = 321 if k and not row["straight"] else 144
                assert f == Fraction(sum(line[440-p:440]), p)
                prev = None
                for t in book:
                    if prev is not None:
                        # Each whole payment drops out modulo one turn.
                        assert (book[t][j]-book[prev][j]+f*(t-prev)) % 1 == 0
                    prev = t


def test_cut_weights_and_availability():
    lab = run_path(str(ECHOES / "cut_clock.py"))
    for leaf in (False, True):
        for d in (2, 3, 5, 12, 24):
            edges = [(i, i+1) for i in range(1, d)]
            if leaf:
                edges += [(i, -i) for i in range(3, d+1, 2)]
            nodes = set().union(*edges)
            neighbours = {u: {v for x, y in edges for v in (x, y)
                              if u in (x, y) and v != u} for u in nodes}
            # Root at 2 so that site 1 is at the far end of an edge.
            todo, children = [2], {}
            for u in todo:
                children[u] = neighbours[u]-set(todo)
                todo.extend(sorted(children[u]))
            for i in nodes:
                x = lab["weights"](children, i)
                assert min(x.values()) > 0 and sum(x.values()) <= 2
                for v in nodes:
                    assert 3*x[v]-sum(x[w] for w in neighbours[v]) == (v == i)
                if i == 1:
                    assert sum(x.values()) < Fraction(67, 100)
                    for r in range(2, d+1):
                        assert sum(x[j] for j in nodes if abs(j) > r) <= Fraction(4, 3*2**r)
            # Directly bound the weights by a rational supersolution.
            alpha, z, y = Fraction(382, 1000), Fraction(39053, 100000), Fraction(43935, 100000)
            assert 1/(3-alpha) < alpha and alpha/(1-alpha) < Fraction(619, 1000)
            assert 1/(3-y) < z and 1/(Fraction(8, 3)-z) < y
            assert (1+z*(1+4*y/3)/(1-z*y))/(3-z) < Fraction(670, 1000)


def test_phases_inside_a_funded_turn():
    lab = run_path(str(ECHOES / "intake.py"))
    for row in lab["C"]["rows"]():
        counts, common = lab["compare"](row)
        assert len(common) == (0 if row["straight"] else 27)
        for root, summaries in counts.items():
            branched = root == 524 and not row["straight"]
            order = (273, 527, 609) if root == 520 else (275, 527, 537)
            n, d = (41, 107) if branched else (55, 144)
            assert len(summaries) == 1
            ((observed, phases, paid), count), = summaries.items()
            assert count == (212 if root == 520 else 148 if branched else 178)
            step = -1 if row["reverse"] else 1
            assert observed == order[::step]
            # Exterior flux from each subtree. The tail has the balance
            # after excluding the collector, first working site and root.
            a, b = Fraction(n, d), Fraction(3*n-d, d)
            left = (a, b, 1-2*a-b)
            right = (b, 3*b, 1-5*b)
            assert paid == (left[::step], right[::step])
            assert a*right[1]-b*right[0] == b > 0
            assert tuple(3*x-y for x, y in zip(left, right)) == (1, 0, 0)
            for advances, inputs in zip(phases, paid):
                assert tuple((1-f) % 1 for f in inputs) == advances
                assert lab["shortest_arc"](advances) == b


def test_minimum_winding_from_two_independent_lift_indices():
    lab = run_path(str(ECHOES / "intake.py"))
    rates = (Fraction(55, 144), Fraction(7, 48), Fraction(41, 107), Fraction(16, 107))
    period = 144*107
    for positive, optimum in ((False, Fraction(56694, 107)), (True, Fraction(64965, 107))):
        worst, lifted, slots = lab["best_lifts"](rates, positive)
        assert max(map(abs, lifted)) == worst == optimum < 608
        assert min(slots) > 0 and sum(slots) == 1
        for f, h in zip(rates, lifted):
            assert h % 1 == f and (not positive or h > 0)
            for s, c in zip(slots, (-1, -3, 5)):
                assert (h*s-c*f) % 1 == 0

        # Independently search over the first-site lifts, not over divisors.
        # The first slot forces g > period/2. Hence 3h_first-h_root,
        # an integer multiple of g of magnitude < 4*608, must vanish.
        # A better solution would have |h_first| < 608/3 on both arms.
        choices = range(0 if positive else -204, 204)
        for i, j in product(choices, repeat=2):
            a, b = 55+144*i, 41+107*j
            g = gcd(a, b)
            if 2*g <= period:
                continue
            # For these two primitive rates all solutions for the
            # individual slots differ by period/g. Test the first
            # positive representative and the time left for the last.
            t1 = -g+(g//period+1)*period
            t2 = -3*g+(3*g//period+1)*period
            if t1+t2 < g:
                assert 3*max(Fraction(abs(a), 144), Fraction(abs(b), 107)) >= worst


def test_time_invariant_classes_of_payment_balances():
    # Build B from the matched contact table. Evaluate det(B) without
    # eliminating leaves and check the drive generator on every site.
    from math import lcm

    m = run_path(str(ECHOES / "memory.py"))
    row = next(m["C"]["rows"]())
    arms = m["C"]["devices"](row)
    periods, sizes = [], []
    for root, first, end, factor in ((520, 273, 567, 48), (524, 275, 516, -107)):
        sites = sorted(arms[root])
        near, children = m["C"]["tree"](row, root, arms[root])
        matrix = [[Fraction(3*(i == j)-(j in near[i])) for j in sites] for i in sites]
        determinant = 1
        for k, pivot in enumerate(matrix):
            assert pivot[k] > 0
            determinant *= pivot[k]
            for i in range(k+1, len(sites)):
                multiple = matrix[i][k]/pivot[k]
                matrix[i] = [a-multiple*b for a, b in zip(matrix[i], pivot)]
        sizes.append(determinant)
        x = m["C"]["weights"](children, first)
        assert all(3*x[u]-sum(x.get(v, 0) for v in near[u]) == (u == first) for u in sites)
        periods.append(lcm(*(v.denominator for v in x.values())))
        y = m["C"]["weights"](children, end)
        assert all((9*factor*y[u]-m["W"][u]) % 9 == 0 for u in sites)
        assert factor*x[end] == (Fraction(1, 3) if root == 520 else -Fraction(1, 3))
    assert sizes == [144, 963] and periods == [144, 321]
    assert sizes[0]*sizes[1] == 9*lcm(*periods)
    # This one register generates all nine values.
    assert m["W"][516] == 1
    assert sum(m["W"][u]*(3-sum(v in m["W"] for v in row["contacts"][str(u)][0])
                         -(u in (273, 275))) for u in m["W"]) % 9 == 0


def test_prepared_messages_in_both_codes():
    m = run_path(str(ECHOES / "memory.py"))
    origin, results, control = m["score"]()
    assert origin == 2 and control == (4, 2472, 6468)
    assert set(results) == {(reverse, q, second)
                            for reverse, q, second in product((False, True), range(9), (False, True))
                            if q or not second}
    for (reverse, q, second), row in results.items():
        seen, missing, errors, changed = row
        assert seen + missing == 891 and 257 <= seen <= 276
        assert changed == seen and errors == 0
        assert results[not reverse, q, second] == row
    assert tuple(map(sum, zip(*results.values()))) == (8940, 21354, 0, 8940)
