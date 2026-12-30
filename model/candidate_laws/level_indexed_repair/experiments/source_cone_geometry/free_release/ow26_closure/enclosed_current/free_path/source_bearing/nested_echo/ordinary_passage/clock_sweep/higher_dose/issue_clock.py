"""Test fixed travel times after giving each local issue and receipt its own port weight."""

from collections import defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE / "joint_clock.py"))
PROP = SOURCE["PROP"]
HOMES = SOURCE["HOMES"]
primitive = SOURCE["primitive"]


def constraints(books, pay, receive):
    # Coordinates are x, y, then six local opcode weights at 35 and six at 18.
    counts = {}
    for n, u in enumerate(HOMES):
        count = [0]*12
        credit = 0
        for op in bytes.fromhex(books.get(str(u), "")):
            count[6*n + op] += 1
            if op >= 3:
                credit += 1
                counts[u, credit] = tuple(count)

    def anchor_date(anchor):
        home, credit, lag = anchor
        return (int(home == 18), -int(lag == "x"), -int(lag == "y")) + counts[home, credit]

    side = defaultdict(dict)
    result = {}
    for (emitter, a), (later, b) in PROP["anchor_comparisons"](books, pay, receive):
        p, *row = (y - x for x, y in zip(anchor_date(a), anchor_date(b)))
        if not p:
            result.setdefault(primitive(row), ((emitter,later),))
        else:
            assert abs(p) == 1
            side[p][tuple(row)] = (emitter,later)
    for lower, event1 in side[1].items():
        for upper, event2 in side[-1].items():
            row = primitive(tuple(a+b for a,b in zip(lower,upper)))
            result.setdefault(row, (event1, event2))
    return result


def observations():
    stock, _, roster, sink, _ = SOURCE["CHECK"]["PREP"]["PREP"]["survey"]()
    for dose, path in [(1, HERE.parent / "books.json.gz"), (2, HERE / "books.json.gz")]:
        for name, record in sorted(SOURCE["BASE"]["records"](path).items()):
            pay, receive = SOURCE["CHECK"]["tickets"](record, stock, roster, sink)
            yield (dose, name), constraints(record["books"], pay, receive)


def direct_equations(books, pay, receive):
    """When send pages are also dated, all direct links in a trial fix the same phase."""
    counts = {}
    for n, u in enumerate(HOMES):
        count = [0]*12
        for page, op in enumerate(bytes.fromhex(books[str(u)]), 1):
            count[6*n + op] += 1
            counts[u, page] = tuple(count)
    lines = []
    for edge, (issue, _) in pay.items():
        u, v, _ = edge
        if {u, v} != {35, 18}:
            continue
        receipt, _ = receive[edge]
        # phase18 - phase35. First two coordinates belong to the two directed delays.
        at_35, at_18 = ((issue, receipt) if u == 35 else (receipt, issue))
        diff = [a-b for a,b in zip(counts[35, at_35], counts[18, at_18])]
        lines.append(((int(u == 35), -int(u == 18), *diff), edge))
    rows = {}
    for i, (old, old_edge) in enumerate(lines):
        for new, new_edge in lines[i+1:]:
            row = primitive(tuple(a-b for a,b in zip(old,new)))
            if next((v for v in row if v), 0) < 0:
                row = tuple(-x for x in row)
            if any(row):
                rows.setdefault(row, (old_edge, new_edge))
    return rows


# Temporary calibration obtained on the 126 one- and two-unit books. The first
# two entries are the propagation times x and y. Each six-entry block lists
# the three outgoing opcodes, then the three incoming opcodes in door order.
WITNESS = (1, 1, 1, 1, 6, 1, 1, 1, 1, 1, 1, 1, 1, 6)


def main():
    union = set()
    checked = 0
    for label, rows in observations():
        assert min(sum(a*b for a, b in zip(row, WITNESS)) for row in rows) >= 1, label
        union.update(rows)
        checked += 1
    assert checked == 126 and len(union) == 2190
    print("Both directional delays equal 1 and all receipt timestamps fit the 126 books.")

    # A stronger interpretation dates each outgoing payment at the running local
    # counter too. Fixed propagation forces equal intervals at the two ends of
    # repeated deliveries in the same direction. A positive linear combination
    # of six port weights would have to vanish under these two observed equalities.
    stock, _, roster, sink, _ = SOURCE["CHECK"]["PREP"]["PREP"]["survey"]()
    records = SOURCE["BASE"]["records"](HERE.parent / "books.json.gz")
    equations = []
    for case, direction in (("18/1", (35, 18)), ("7/1", (18, 35))):
        rec = records[case]
        pay, receive = SOURCE["CHECK"]["tickets"](rec, stock, roster, sink)
        required = {(*direction, 1), (*direction, 2)}
        choices = direct_equations(rec["books"], pay, receive)
        equation, = (row for row, pair in choices.items() if set(pair) == required)
        equations.append(equation)
    combined = tuple(a-b for a,b in zip(*equations))
    assert combined == (0,0, 1,1,0,0,1,1, 0,0,1,1,0,0)
    print("Dating the sends by the same local counter is incompatible with positive "
          "port weights on the two single-purchase books 18/1 and 7/1.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
