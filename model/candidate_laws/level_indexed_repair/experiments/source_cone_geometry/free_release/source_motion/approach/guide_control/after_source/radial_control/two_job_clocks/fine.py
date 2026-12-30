"""Date all 57 issues per paid motor, retaining arbitrary phases between observers."""

from fractions import Fraction as F
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READ = run_path(str(HERE / "read.py"))
SOLVE = run_path(str(HERE / "bounds.py"))


def intervening(order, first, last, candidates):
    """Return candidates descended from first and ancestral to last."""
    after = {first}
    for node in TopologicalSorter(order).static_order():
        if after.intersection(order[node]):
            after.add(node)
    before = set()
    queue = [last]
    while queue:
        node = queue.pop()
        if node not in before:
            before.add(node)
            queue.extend(order[node])
    return (after & before & candidates) - {first, last}


def refined_books(panel, unclocked):
    original = READ["records"](panel, unclocked)
    rows = (
        (mode, occupancy, label, row["timing"])
        for mode, preparations in panel["trials"].items()
        for occupancy, source in preparations.items()
        for label, row in source["trials"].items()
        if label.split("/")[1] == "2"
    )
    optical = READ["LAB"]["OPT"]
    result = []
    vacancy_checked = 0
    for (mode, occupancy, label, shot), (order, original_anchors) in zip(
        rows, original, strict=True
    ):
        _, tickets, native_order = optical["books"](
            shot["prior"], shot["words"], panel["roster"]
        )
        assert native_order == order
        anchors = dict(original_anchors)
        drivers = set(shot["drivers"])
        issues = {u for u in tickets if u[0] in drivers}
        for driver in drivers:
            paid = sorted(u for u in issues if u[0] == driver)
            assert len(paid) == 57
            # Keep the phase of the original named door. The first issue of
            # the spring need not be the issue to that particular recipient.
            k = next(i for i, u in enumerate(paid) if u in anchors)
            assert anchors[paid[k]] == (driver, 1)
            for i, u in enumerate(paid):
                refined = (driver, 1 + F(i - k, 3))
                if u in anchors:
                    assert refined == anchors[u]
                anchors[u] = refined
        if (mode, occupancy, label) == ("ring", "0", "15/2"):
            names = {value: key for key, value in original_anchors.items()}
            start = names[(False, "Y"), 0]
            turn = names[(False, "turn"), 0]
            stop = names[(False, "O"), 0]
            assert not intervening(order, start, turn, issues)
            assert not intervening(order, start, stop, issues)
            vacancy_checked += 1
        result.append((order, anchors))
    assert vacancy_checked == 1
    return result


def certify(panel, unclocked):
    """Check two full-history accounts with the same ten observer phases."""
    books = refined_books(panel, unclocked)
    gap = F(1, 2**20)
    constraints = {}
    models = {}

    def lower(i, j, n):
        constraints[i, j] = max(constraints.get((i, j), n), n)

    for model, vacant_out in (("equal", F(1, 2)), ("short", F(1, 8192))):
        labelled = []
        for order, fixed in books:
            anchors = {
                node: ((model, *home) if isinstance(home, tuple) else home, offset)
                for node, (home, offset) in fixed.items()
            }
            labelled.append((order, anchors))
        models[model] = labelled
        for (i, j), n in SOLVE["constraints"](labelled, gap).items():
            lower(i, j, n)
        for occupied in (False, True):
            v = F(1, 2) if occupied else vacant_out
            for a, b, value in (("P", "Y", F(1, 2)), ("Y", "O", v)):
                i, j = (model, occupied, a), (model, occupied, b)
                lower(i, j, value)
                lower(j, i, -value)

    bounds = SOLVE["closure"](constraints)
    assert bounds
    phases = {}
    for (i, j), lower_bound in bounds.items():
        phases[j] = max(phases.get(j, 0), lower_bound)
    assert len([site for site in phases if isinstance(site, int)]) == 10
    ratios = []
    for model, labelled in models.items():
        SOLVE["replay"](labelled, phases, gap)
        totals = []
        for occupied in (False, True):
            p, y, o = [phases[model, occupied, k] for k in ("P", "Y", "O")]
            totals.append((o - y) * (o - p))
        ratios.append(totals[1] / totals[0])
    assert ratios == [1, F(33554432, 4097)]
    return tuple(ratios)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = READ["load"](HERE / "clocked.json.gz")
    previous = READ["load"](HERE.parent / "books192.json.gz")
    for width, panel in data.items():
        print(
            "Collar",
            width,
            "paid-motor ratio witnesses:",
            *certify(panel, previous[width]),
        )
