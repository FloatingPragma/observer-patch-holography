"""Test travel delays that grow linearly with the sending observer's measured queue."""

from collections import defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
J = run_path(str(HERE / "joint_clock.py"))
HOMES = J["HOMES"]


def local_readings(record, stock):
    """Credit-door counts and spendable grants left immediately after an issue."""
    counts, waiting = {}, {}
    for j, home in enumerate(HOMES):
        number, inventory = 0, stock[home]
        doors = [0] * 6
        funding = {cut: sum(values) for cut, *values in record["grants"].get(str(home), [])}
        for cut, op in enumerate(bytes.fromhex(record["books"].get(str(home), ""))):
            inventory += funding.get(cut, 0)
            if op < 3:
                inventory -= 1
                assert inventory >= 1
                waiting[home, cut + 1] = inventory - 1
            else:
                inventory += 1
                number += 1
                doors[3*j + op-3] += 1
                counts[home, number] = tuple(doors)
    return counts, waiting


def constraints(record, stock, pay, receive):
    counts, waiting = local_readings(record, stock)

    def date(event, anchor):
        home, which, lag = anchor
        return ((int(home == 18), -int(lag == "x"), -int(lag == "y"),
                 -waiting[event] if lag else 0) + counts[home, which])

    sides = defaultdict(dict)
    rows = {}
    for (first, a), (last, b) in J["PROP"]["anchor_comparisons"](record["books"], pay, receive):
        phase, *row = (y-x for x, y in zip(date(first, a), date(last, b)))
        if not phase:
            rows.setdefault(J["primitive"](row), ((first, last),))
        else:
            assert abs(phase) == 1
            sides[phase].setdefault(tuple(row), (first, last))
    for lo, lo_event in sides[1].items():
        for hi, hi_event in sides[-1].items():
            both = J["primitive"](tuple(x+y for x,y in zip(lo,hi)))
            rows.setdefault(both, (lo_event, hi_event))
    return rows


def observations():
    stock, _, roster, sink, _ = J["CHECK"]["PREP"]["PREP"]["survey"]()
    for dose, path in ((1, HERE.parent / "books.json.gz"), (2, HERE / "books.json.gz")):
        for name, record in sorted(J["BASE"]["records"](path).items()):
            pay, receipt = J["CHECK"]["tickets"](record, stock, roster, sink)
            yield (dose, name), constraints(record, stock, pay, receipt)


def run():
    rows = dict(observations())
    assert len(rows) == 126
    # Coordinates: directed delays x,y; queue coefficient k; 35's three
    # incoming-door weights, followed by 18's. Each displayed row is strict.
    first = (0, 0, 0, 0, -1, -1, 0, 0, 1)
    assert rows[1, "18/1"][first] == (((35, 7), (18, 8)), ((18, 6), (35, 3)))
    assert rows[2, "35/2"][tuple(-v for v in first)] == (
        ((35, 1), (35, 2)), ((35, 6), (35, 7)))
    # Together these require both signs of the very same weighted duration.
    print("126 books. One-unit 18/1 requires w18[2] > w35[1] + w35[2].")
    print("Two-unit 35/2 requires the opposite when the two direct delays agree.")

    stock, _, roster, sink, _ = J["CHECK"]["PREP"]["PREP"]["survey"]()
    held = J["BASE"]["records"](HERE / "books.json.gz")["35/2"]
    payments, receipts = J["CHECK"]["tickets"](held, stock, roster, sink)
    _, waiting = local_readings(held, stock)
    flights = [(payments[35, 18, n][0], receipts[35, 18, n][0]) for n in (1, 2)]
    assert flights == [(2, 3), (6, 5)]
    assert [waiting[35, out] for out, _ in flights] == [0, 0]
    assert held["grants"]["35"] == [[2, 2]]
    assert "18" not in held["grants"]
    for _, arrival in flights:
        earlier = bytes.fromhex(held["books"]["18"])[:arrival-1]
        before = stock[18] + sum(1 if op >= 3 else -1 for op in earlier)
        assert before == 1
    print("Both 35→18 sends leave just one resident; both arrive at a single resident.")
    print("A grant of two at the first outgoing cut follows that issue. Counting it")
    print("in the first queue would give 2 then 0 and cannot make the second slower.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run()
