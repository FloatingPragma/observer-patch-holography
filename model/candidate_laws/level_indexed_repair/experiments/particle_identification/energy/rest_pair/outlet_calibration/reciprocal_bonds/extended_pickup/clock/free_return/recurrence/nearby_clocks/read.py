"""Test surrounding receipt counts against the order of eight named signed events."""

from collections import Counter
from fractions import Fraction
from itertools import accumulate, combinations, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
EXPERIMENTS = next(p for p in HERE.parents if p.name == "experiments")
GRAVITY = (
    EXPERIMENTS
    / "source_cone_geometry/free_release/ow26_closure/enclosed_current"
    / "free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose"
    / "signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices"
    / "work_chart/source_meter/source_profile/exterior_flights"
)
FLIGHT = run_path(str(GRAVITY / "read.py"))


def neighbours(roster, home, depth):
    reached = {home}
    frontier = {home}
    for _ in range(depth):
        layer = {v for u in frontier for v in roster[u][0] if v in roster}
        frontier = layer - reached
        reached.update(frontier)
    return reached - {home}


def group_clock(walk, marks, group):
    # Marks index the receiving station, so count (earlier mark, later mark].
    return tuple(
        sum(u in group for u in walk[a + 1 : b + 1]) for a, b in zip(marks, marks[1:])
    )


def feasible(a, b, ta, tb):
    """Open interval for conversion k>0. A dates are a_i, B dates are offset+k*b_j."""
    if not all(x > 0 for x in (*a, *b)):
        return None
    earlier, later = [], []
    for loc_a, phase_a in zip(ta, accumulate(a, initial=0), strict=True):
        for loc_b, phase_b in zip(tb, accumulate(b, initial=0), strict=True):
            assert loc_a != loc_b
            (earlier if loc_a < loc_b else later).append((phase_a, phase_b))
    lo, hi = Fraction(0), None
    for a0, b0 in earlier:
        for a1, b1 in later:
            # Lower bound on the offset is strictly smaller than the upper.
            delta_a, delta_b = a0 - a1, b0 - b1
            if not delta_b:
                if delta_a >= 0:
                    return None
                continue
            edge = Fraction(delta_a, delta_b)
            if delta_b > 0:
                lo = max(lo, edge)
            else:
                hi = edge if hi is None else min(hi, edge)
    return (lo, hi) if hi is None or lo < hi else None


def fits(bounds, scale):
    return (
        bounds is not None
        and bounds[0] < scale
        and (bounds[1] is None or scale < bounds[1])
    )


def joined(bounds):
    if not bounds:
        return Fraction(0), None
    if None in bounds:
        return None
    lo = max(x for x, _ in bounds)
    hi = min((y for _, y in bounds if y is not None), default=None)
    return (lo, hi) if hi is None or lo < hi else None


def prefix_events(walk, book_a, book_b, sink):
    times = {}
    for t, u in enumerate(walk[1:], 1):
        if u != sink:
            times.setdefault(u, []).append(t)
    result = {}
    for u in times.keys() - {7, 52}:
        raws = [bytes.fromhex(book.get(str(u), "")) for book in (book_a, book_b)]
        stop = next(
            (i for i, (x, y) in enumerate(zip(*raws)) if x != y), min(map(len, raws))
        )
        n = sum(word >= 3 for word in raws[0][:stop])
        for i, t in enumerate(times[u][:n]):
            result[u, i] = t
    return result


def date_controls(walks, books, sink):
    event_times = [prefix_events(w, *books, sink) for w in walks]
    assert event_times[0].keys() == event_times[1].keys()
    inversions = []
    for a, b in combinations(event_times[0], 2):
        if a[0] == b[0]:
            continue
        pa, pb = (tuple(t[e] for t in event_times) for e in (a, b))
        if (pa[0] - pb[0]) * (pa[1] - pb[1]) < 0:
            inversions.append((max(*pa, *pb), a, b, pa, pb))
    return inversions


def receipt_order(walk):
    marks = [[t for t, u in enumerate(walk[1:], 1) if u == h][:4] for h in (5, 7)]
    if any(len(m) != 4 for m in marks):
        return marks, ""
    ordered = sorted((t, u) for u, m in zip((5, 7), marks, strict=True) for t in m)
    return marks, "".join(str(u) for _, u in ordered)


def direct_fit(points, marks, k):
    """Independent fixed-scale check by constructing possible relative origins."""
    dated = [list(accumulate(x, initial=0)) for x in points]
    if any(x <= 0 for triple in points for x in triple):
        return False
    lower, upper = [], []
    for i, a in enumerate(marks[0]):
        for j, b in enumerate(marks[1]):
            (lower if a < b else upper).append(dated[0][i] - k * dated[1][j])
    return not lower or not upper or max(lower) < min(upper)


def held_test(tape, roster, sink, groups, previous):
    route = FLIGHT["BASE"]["P"]["FREE_READ"]["recorded_route"]
    tickets = FLIGHT["BASE"]["P"]["FREE_READ"]["P"]["tickets"]
    scale = Fraction(6, 5)
    for name, row in tape["roster"].items():
        u = int(name)
        assert u not in roster or row == roster[u]
        roster[u] = row
    sites = (5, 12, 25)
    menu = [v for v in product(range(7), repeat=3) if max(v) == 6]
    assert len(menu) == 127 and set(tape["cases"]) == {
        ",".join(map(str, v)) for v in menu
    }
    decisions, orders = {}, Counter()
    for v in menu:
        case = tape["cases"][",".join(map(str, v))]
        assert case["admissions"] == [
            [u, tape["starting_pages"][str(u)], n]
            for u, n in zip(sites, v, strict=True)
            if n
        ]
        tickets(case["paid"], roster, sink)
        assert set(case["buyers"]) == {"7", "52"}
        for buyer in (7, 52):
            t = case["buyers"][str(buyer)]
            assert t["admission"] == [
                buyer,
                tape["starting_pages"][str(buyer)]
                + len(bytes.fromhex(case["paid"].get(str(buyer), ""))),
                1,
            ]
            w, _ = route(buyer, t["paid"], roster, sink)
            marks, order = receipt_order(w)
            if not order:
                continue
            orders[order] += 1
            phases = [group_clock(w, m, g) for m, g in zip(marks, groups, strict=True)]
            b = feasible(*phases, *marks)
            for k in (1, scale):
                assert direct_fit(phases, marks, k) == fits(b, k)
            decisions[(*v, buyer)] = (b, phases, order)
    print("New eligible orders", sorted(orders.items()), "of 254 flights")
    for k in (1, scale):
        failed = [key for key, (b, _, _) in decisions.items() if not fits(b, k)]
        detail = (failed[0], decisions[failed[0]]) if failed else None
        print(
            "scale",
            k,
            "passed",
            len(decisions) - len(failed),
            "/",
            len(decisions),
            "failures",
            failed,
            "first",
            detail,
        )
    bounds = [b for b, _, _ in decisions.values()]
    print(
        "New common ratios",
        joined(bounds),
        "combined",
        joined(bounds + list(previous.values())),
    )
    assert orders == {
        "75557775": 4,
        "75777555": 4,
        "77555775": 5,
        "77575575": 4,
        "77757555": 8,
    }
    assert len(decisions) == 25 and all(fits(b, 1) and fits(b, scale) for b in bounds)
    assert joined(bounds) == (Fraction(6, 7), Fraction(16, 11))
    assert joined(bounds + list(previous.values())) == (Fraction(1), Fraction(16, 11))
    return decisions, orders


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    opened = FLIGHT["load"](GRAVITY.parent / "books.json.gz")
    archive = FLIGHT["load"](GRAVITY / "books.json.gz")
    _, _, roster, sink, _ = FLIGHT["P"]["PRIOR"]["input_opening"]()
    for ext in (opened["enrolled"], archive["roster"]):
        for key, entries in ext.items():
            u = int(key)
            assert u not in roster or roster[u] == entries
            roster[u] = entries
    route = FLIGHT["BASE"]["P"]["FREE_READ"]["recorded_route"]
    groups = {d: [neighbours(roster, home, d) for home in (5, 7)] for d in (1, 2)}
    (main_key,) = [
        key
        for key, case in opened["cases"].items()
        if case["funding"] == {"12": 1, "25": 4}
    ]
    decisions = {d: {} for d in groups}
    orders = Counter()
    examples = {}
    flips = {}
    paid_bonds = set()
    for key, delivered in archive["flights"].items():
        walks, books = [], []
        for buyer in (7, 52):
            book = delivered[str(buyer)]
            walk, edges = route(buyer, book, roster, sink)
            paid_bonds.update(frozenset(bond) for bond in edges)
            walks.append(walk)
            books.append(book)
            marks, order = receipt_order(walk)
            if not order:
                continue
            orders[order] += 1
            for d, pair in groups.items():
                phases = [
                    group_clock(walk, m, g) for m, g in zip(marks, pair, strict=True)
                ]
                bounds = feasible(*phases, *marks)
                decisions[d][key, buyer] = bounds
                if (key, buyer) == (main_key, 7):
                    assert marks == [[2, 14, 16, 18], [4, 6, 10, 20]]
                    a, b = phases
                    if min(*a, *b) > 0:
                        closed_form = (
                            Fraction(a[1] + a[2], b[2]),
                            Fraction(a[0], b[0] + b[1]),
                        )
                        assert bounds == (
                            closed_form if closed_form[0] < closed_form[1] else None
                        )
                    examples[d] = phases, bounds
        changes = date_controls(walks, books, sink)
        if changes:
            flips[key] = min(changes)
    for h, immediate, extended in zip((5, 7), groups[1], groups[2], strict=True):
        assert all(frozenset((h, u)) in paid_bonds for u in immediate)
        assert all(
            any(frozenset((u, v)) in paid_bonds for u in immediate)
            for v in extended - immediate
        )
    assert (
        len(archive["flights"]) == 218
        and sum(orders.values()) == 22
        and len(orders) == 6
    )
    assert examples[1] == ([(3, 1, 1), (1, 2, 3)], (Fraction(2, 3), Fraction(1)))
    assert examples[2] == ([(7, 1, 1), (1, 3, 7)], (Fraction(2, 7), Fraction(7, 4)))
    assert [sum(v is not None for v in c.values()) for c in decisions.values()] == [
        20,
        22,
    ]
    assert [sum(fits(v, 1) for v in c.values()) for c in decisions.values()] == [8, 21]
    assert joined(list(decisions[1].values())) is None
    assert joined(list(decisions[2].values())) == (Fraction(1), Fraction(16, 11))
    print("groups", groups, "target", examples)
    print("receipt order on all qualifying flights", sorted(orders.items()))
    for d, trials in decisions.items():
        counts = Counter(trials.values())
        print(
            "depth",
            d,
            "admissible ratio intervals",
            counts,
            "equal scale",
            sum(fits(v, 1) for v in trials.values()),
            "joint",
            joined(list(trials.values())),
        )
    first = min(flips.values())[0]
    print(
        "receipt order inversions",
        len(flips),
        "smallest last transfer",
        first,
        "shortest example includes receivers 9 and 56",
    )
    key = "44b9e7063ba9ec05"
    assert opened["cases"][key]["funding"] == {"5": 4, "12": 2}
    assert len(flips) == 68 and first == flips[key][0] == 17
    for buyer, expected in ((7, (4, 15)), (52, (17, 2))):
        book = archive["flights"][key][str(buyer)]
        path, _ = route(buyer, book, roster, sink)
        for home, position, word, payer in zip(
            (9, 56), expected, (4, 3), (18, 35), strict=True
        ):
            assert path.index(home) == position and path[position - 1] == payer
            assert (
                bytes.fromhex(book[str(home)])[0] == word
                and roster[home][1][word - 3] == payer
            )
    held_test(
        FLIGHT["load"](HERE / "holdout.json.gz"), roster, sink, groups[2], decisions[2]
    )
    return decisions, examples, orders


if __name__ == "__main__":
    main()
