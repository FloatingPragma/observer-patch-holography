"""A change in handling can defeat even the comparison across three gaps."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path
import sys

B = run_path(str(Path(__file__).with_name("dual_read.py")))
C, R, A, D, U, L, W, add = (B[k] for k in ("C", "R", "A", "D", "U", "L", "W", "add"))


def panel(chart, area, raw):
    visible = {k: v for k, v in raw.items() if int(k) in area}
    previous = {}
    groups = C["intakes"](chart, visible)
    for p, u in {(p, u) for p, u, _ in groups}:
        for i, door in enumerate(B["previous_doors"](chart, visible, p, u), 1):
            previous[p, u, i] = -1 if door is None else door
    return [(a, b, (*term, previous[a], previous[b]), payers)
            for a, b, term, payers in C["passages"](chart, area, raw)]


def separate(cal, target):
    """Choose one free coefficient, solve for all pivots in exact arithmetic."""
    available = cal.keys.copy()
    for t in target:
        available.setdefault(t, len(available))
    rest = A["reduce_row"]({available[t]: x for t, x in target.items()}, cal.basis)
    assert rest
    weights = {max(rest): Fraction(1)}
    for j, row in sorted(cal.basis.items()):
        total = sum(v*weights[i] for i, v in row.items() if i in weights)
        if total:
            weights[j] = -total/row[j]
    return {t: weights[i] for t, i in available.items() if i in weights}


def integrate(edges, shift):
    """Verify every delay directly, including equations not chosen as pivots."""
    graph = B["graph"](edges)
    offsets = {}
    for start in graph:
        if start in offsets:
            continue
        offsets[start] = 0
        queue = [start]
        for a in queue:
            for b, t, sign in graph[a]:
                if b not in offsets:
                    offsets[b] = offsets[a] + sign*shift.get(t, 0)
                    queue.append(b)
    for a, b, t, _ in edges:
        assert offsets[b]-offsets[a] == shift.get(t, 0)
    return offsets


def counterexample(chart, area, training):
    flight = B["load"]("exit")["10/1"]["trials"]["0/0"]["books"]["26/23/0/plain/0/0"]["books"]
    panels = [panel(chart, area, raw) for raw in (*training, flight)]
    assert len(panels) == 35
    g = B["graph"](panels[-1])
    left = B["span"](g, (D, U, 4), (D, U, 7))
    right = B["span"](g, (L, W, 4), (L, W, 7))
    assert left and right
    target = add(left, right, -1)
    # Even granting every circuit on the flight, including T and I.
    shift = separate(A["Calibration"](*panels), target)
    delta = sum(n*shift.get(t, 0) for t, n in target.items())
    assert delta
    for edges in panels:
        dates = integrate(edges, shift)
    first = dates[D, U, 7] - dates[D, U, 4]
    second = dates[L, W, 7] - dates[L, W, 4]
    assert first - second == delta
    print("34 purchases and one flight admit a change that separates the two spans.")


def intervals(chart, area, raw):
    assert str(B["T"]) not in raw
    g = B["graph"](panel(chart, area, raw))
    for p, u in ((D, U), (L, W)):
        row = B["span"](g, (p, u, 4), (p, u, 7))
        assert row and sum(row.values()) == 6
        yield row


def wait_difference(cal, control, standard, flights):
    """Use a subset of passage equations present in *every* early flight."""
    first, last = (B["T"], U, 1), (D, U, 12)
    shared = set.intersection(*(set(edges) for edges in flights))
    rows = [e for e in flights[0] if e in shared and e[2] in cal.keys
            and max(e[0][2], e[1][2]) <= 12]
    assert len(rows) == 272
    current = B["span"](B["graph"](rows), first, last)
    assert current
    # Retain the calibration pivots. These circuits involve only terms
    # already observed in calibration, and no other release's book.
    basis = cal.basis.copy()
    for loop in A["T"]["circuits"](rows):
        row = A["reduce_row"](cal.encode(loop), basis)
        if row:
            basis[max(row)] = row
    target = add(add(current, control, -1), standard, -1)
    assert not A["reduce_row"](cal.encode(target), basis)


def reply(chart, local):
    """Read the previous door at both ends of U's wait."""
    t = B["T"]
    u = bytes.fromhex(local[str(U)])
    m = u[:u.index(5)].count(4)
    assert B["previous_doors"](chart, local, t, U)[0] == {8: 1, 9: 2, 10: 0, 11: 1}[m]
    assert B["previous_doors"](chart, local, D, U)[11] == 0
    return m


def transfer(chart, area, purchases, swap):
    """Calibrate the common standard before using any flight circuits."""
    assert len(purchases) == 42
    training = [panel(chart, area, raw) for raw in purchases.values()]
    cal = A["Calibration"](*training, select=C["W"]["thin"])

    def visible(raw):
        return {k: v for k, v in raw.items() if int(k) in area and int(k) != B["T"]}

    # The independent standard is an earlier empty opening, with both
    # supplies. Neither its circuits nor its endpoint intervals train cal.
    baseline = B["load"]("holdout")["10/1"]["trials"]["0/0"]["books"]
    blank = baseline[f"24/22/0/vacant/0/{swap}"]["books"]
    reference, other = intervals(chart, area, visible(blank))
    assert cal.implies(add(other, reference, -1))
    assert reply(chart, visible(blank)) == 11
    first, last = (B["T"], U, 1), (D, U, 12)
    control = B["span"](B["graph"](panel(chart, area, visible(blank))), first, last)
    assert control
    seen, early, counts = set(), [], {}
    trials = 0
    for label, lab in B["load"]("exit").items():
        if not label.startswith("10/"):
            continue  # The two widths are matched separately by dual_read.
        for group in lab["trials"].values():
            for case, record in group["books"].items():
                if int(case.split("/")[-1]) != swap:
                    continue
                trials += 1
                local = visible(record["books"])
                m = reply(chart, local)
                counts[m] = counts.get(m, 0) + 1
                stamp = tuple(sorted(local.items()))
                if stamp not in seen:
                    for row in intervals(chart, area, local):
                        assert cal.implies(add(row, reference, -1))
                    if m == 8:
                        early.append(panel(chart, area, local))
                    if m == 11:
                        wait = B["span"](B["graph"](panel(chart, area, local)), first, last)
                        assert wait and cal.implies(add(wait, control, -1))
                    seen.add(stamp)
    assert (trials, len(seen), len(early)) == (384, 60, 12)
    assert counts == {8: 64, 9: 48, 10: 32, 11: 240}
    wait_difference(cal, control, reference, early)


def check():
    chart, _, area, *_, reverse = B["train"]()
    early = R["load"]("rate")["training"]["pulses"]
    previous = C["W"]["archive"]()["pulses"]
    later = B["load"]("pulses")["pulses"]
    base = early | {str(i): previous[str(i)] for i in range(194, 212)} | later
    counterexample(chart, area, list(base.values()))
    network = C["W"]["R"]["load"](
        "weighed_network.json.gz",
        "71df163ca8e17ed84244000d9ae17abe1171c9ae8af8b3e62a0bedcf44b0cecc",
    )
    for k, pair in network["chart"].items():
        assert chart.setdefault(int(k), pair) == pair
    extra = {str(i): network["pulses"][str(i)] for i in range(215, 223)}
    transfer(chart, area, base | extra, 0)
    switched = B["reversed_books"](base, "reversed") | B["reversed_books"](extra, "network")
    transfer(reverse[0], area, switched, 1)
    print("42 purchases per priority: U and W recover the empty-launch span on all 768 settings.")
    print("U waits one extra calibrated span on 128 early replies and matches the control on 480.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions. No arguments needed.")
    check()
