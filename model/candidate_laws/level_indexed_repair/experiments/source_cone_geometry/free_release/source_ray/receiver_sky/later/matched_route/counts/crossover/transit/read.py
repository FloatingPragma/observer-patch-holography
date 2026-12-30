"""Recover the sharp travel-time bounds from signed event orders and E's marks."""

from bisect import bisect_left
from collections import defaultdict
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE.parents[1] / "read.py"))["SOURCE"]
SCALE = 4096  # A rational grid for explicit witnesses. The proof covers real intervals.


def admits(order, sequence, anchors):
    """Extend every fixed date. Insert other entries strictly between grid points."""
    spacing = len(sequence) + 1
    dates = {}
    start = (min(anchors.values()) - 1) * spacing
    for node in sequence:
        earliest = max((dates[p] + 1 for p in order[node]), default=start)
        if node in anchors:
            fixed = anchors[node] * spacing
            if fixed < earliest:
                return False
            earliest = fixed
        dates[node] = earliest
    return True


def clock_limits(order, sequence, marks):
    """Latest predecessor and earliest successor among E's dated marks."""
    indices = {node: k for k, node in enumerate(marks, 1)}
    before, after = {}, {}
    end = len(marks) + 1
    for n in sequence:
        before[n] = max((before[p] for p in order[n]), default=0)
        before[n] = max(before[n], indices.get(n, 0))
    for n in reversed(sequence):
        after[n] = min(after.get(n, end), indices.get(n, end))
        for p in order[n]:
            after[p] = min(after.get(p, end), after[n])
    return before, after


def retired_component(tickets, start):
    neighbors = defaultdict(set)
    for _, p, q, _, _ in tickets:
        neighbors[p].add(q)
        neighbors[q].add(p)
    seen = {start}
    todo = [start]
    while todo:
        for q in neighbors[todo.pop()] - seen:
            seen.add(q)
            todo.append(q)
    return seen


def read(row, chart):
    _, c, e, de, dc, _ = row["homes"]
    _, tickets, order = SOURCE["OPT"]["books"](row["prior"], row["words"], chart)
    sequence = tuple(TopologicalSorter(order).static_order())
    listed = row["science"] + row["retired"]
    assert {(p, i): (q, j) for _, p, q, i, j in listed} == tickets
    assert len(listed) == len(tickets)
    marks = {e: [], c: []}
    for phase, p, q, _, j in row["retired"]:
        if phase == "clock" and (p, q) in ((de, e), (dc, c)):
            marks[q].append((q, j))
    assert all(len(m) == 313 and m == sorted(m) for m in marks.values())
    # This partition licenses a change of phase on one component for unequal delays.
    assert retired_component(row["retired"], e).isdisjoint(
        retired_component(row["retired"], c)
    )
    if not row["science"]:
        assert not row["episodes"]
        return set()

    science = {}
    for label, p, q, i, j in row["science"]:
        phase, index = label.split("/")
        key = int(index), phase
        assert key not in science
        assert (p, q) == ((c, e) if phase == "reply" else (e, c))
        science[key] = ((p, i), (q, j))
    assert len(science) == 63
    bins = {}
    upper = {}
    for i, ep in enumerate(row["episodes"]):
        s, occupied = ep["start"], ep["stock"]
        assert s == 3 + 15 * i
        limits = {"request": 2 if occupied else 8, "reply": 2, "second": 2}
        if occupied:
            later = row["episodes"][i + 1 : i + 2]
            limits["second"] = (11 if later[0]["stock"] else 17) if later else None
        for phase, k in (
            ("request", s),
            ("second", s + 6),
            ("reply", s + (1 if occupied else 7)),
        ):
            key = i, phase
            p, q = science[key]
            assert bisect_left(marks[p[0]], p) == bisect_left(marks[q[0]], q) == k
            bins[key] = k
            upper[key] = limits[phase]
        funding = science[i, "request" if occupied else "second"]
        reply = science[i, "reply"]
        assert (
            funding[1][1] < reply[0][1]
            and bins[i, "reply"] == bins[i, "request" if occupied else "second"] + 1
        )
    assert len(set(bins.values())) == len(science)

    fixed_e = {m: i * SCALE for i, m in enumerate(marks[e], 1)}

    def witness(offset, lengths):
        # First build a reciprocal account in each bin; translate C's component.
        anchors = fixed_e | {m: i * SCALE + offset for i, m in enumerate(marks[c], 1)}
        for key, (p, q) in science.items():
            delay = lengths[key]
            assert 0 < delay < SCALE and delay % 2 == 0
            issue = bins[key] * SCALE + (SCALE - delay) // 2
            anchors[p] = issue + (offset if p[0] == c else 0)
            anchors[q] = issue + delay + (offset if q[0] == c else 0)
        assert admits(order, sequence, anchors)
        return {key: anchors[q] - anchors[p] for key, (p, q) in science.items()}

    for outward, inward in ((4, 4), (4094, 4094), (8184, 4), (4, 8184)):
        delay, offset = (outward + inward) // 2, (outward - inward) // 2
        measured = witness(offset, dict.fromkeys(science, delay))
        assert all(
            t == (inward if key[1] == "reply" else outward)
            for key, t in measured.items()
        )
    varying = {key: 4 if row["episodes"][key[0]]["stock"] else 4092 for key in science}
    assert witness(0, varying) == varying
    reverse = {key: SCALE - length for key, length in varying.items()}
    assert witness(0, reverse) == reverse

    before, after = clock_limits(order, sequence, marks[e])
    for key, (payer, receiver) in science.items():
        lo, hi = before[payer], after[receiver]
        assert 1 <= lo <= len(marks[e])
        finite = hi <= len(marks[e])
        assert (hi - lo if finite else None) == upper[key]
        # Test near each sharp upper endpoint and a large finite flight in the open tail.
        issue = lo * SCALE + 1
        receipt = hi * SCALE - 1 if finite else 1_000_000 * SCALE
        assert admits(order, sequence, fixed_e | {payer: issue, receiver: receipt})
        if finite:
            assert not admits(
                order, sequence, fixed_e | {payer: issue, receiver: hi * SCALE}
            )
    return set(upper.values())


def main():
    archives = (
        HERE.parent / "books.json.gz",
        HERE.parent / "reparked.json.gz",
        HERE.parents[1] / "transfer/books.json.gz",
    )
    distinct = set()
    for archive in archives:
        panels = SOURCE["M"]["load"](archive)
        assert panels["14"]["trials"] == panels["18"]["trials"]
        for width, panel in panels.items():
            results = set()
            for opening in panel["trials"].values():
                for row in opening.get("continuation", {}).values():
                    results.update(read(row, panel["roster"]))
            print(
                archive.parent.name,
                archive.name,
                width,
                "individual suprema",
                sorted(x for x in results if x is not None),
                "unbounded",
                None in results,
            )
            distinct.update(results)
    assert distinct == {2, 8, 11, 17, None}
    print(
        "All signed orders accept both directional extremes and both source-delay signs."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
