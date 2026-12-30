"""Test the three clock predictions registered before the doubled purchase."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
CHECK = run_path(str(HERE / "check.py"))
CLOCKS = (((3, 2, 1), (1, 1, 4)), ((4, 2, 1), (2, 1, 4)))


def main():
    stock, _, roster, sink, _ = BASE["PASSAGE"]["PREP"]["survey"]()
    records = BASE["records"](HERE / "books.json.gz")
    assert records.keys() == CHECK["PREP"]["cases"]().keys()
    all_rows = set()
    rates = BASE["RATES"]
    totals = [0, 0, 0]
    for rec in records.values():
        sent, received = CHECK["tickets"](rec, stock, roster, sink)
        books = rec["books"]
        links = BASE["ORDER"](books, sent, received)
        rows = rates["cycles"](books, links)
        all_rows.update(rows)
        for i, pair in enumerate(CLOCKS):
            totals[i] += rates["feasible_calendar"](books, links, dict(zip(rates["HOMES"], pair)))
        totals[2] += BASE["tolerance"](books, links, rows, Fraction(9, 4), Fraction(1))
    assert totals == [63, 63, 63]
    assert all(c+d > 0 and a+b <= 2*(c+d) for a, b, c, d, _ in all_rows)
    assert {(0, 2, 1, 0, 2), (2, 0, 0, 1, 2)} <= all_rows
    print("Two frozen calendars and the frozen raw-period tolerance each pass 63/63.")
    # Identify a physical measurement that would decide between the calendars.
    sample = BASE["records"](HERE.parent / "books.json.gz")["35/2"]
    ports = [op-3 for op in bytes.fromhex(sample["books"]["35"]) if op >= 3]
    assert [roster[35][1][rank] for rank in ports] == [18, 52, 56, 18]
    prep = BASE["PASSAGE"]["PREP"]
    free = prep["FREE"]
    law = next(p for p in HERE.parents if (p / "three_phase.py").exists())
    bright = run_path(str(law / "three_phase.py"))["bright"]
    prior = prep["BASE"]["source_pages"](
        prep["BASE"]["load_file"](free.parent / "books.json.gz")["202/1477"],
        prep["BASE"]["load_file"](free.parent / "projected/neighbours.json.gz")["202/1477"], 5, 96)
    previous = sum(op >= 3 for op in bytes.fromhex(prior["35"]))
    assert previous == 31
    for credit, position in zip(range(previous+2, previous+5), (0, 1, 2)):
        assert [k for k in range(3) if bright(0, credit, 1, k)] == [position]
        assert credit // 3 == 11
    ratios = [Fraction(at35[ports[3]], at35[ports[2]]) for at35, _ in CLOCKS]
    assert ratios == [3, 4]
    print("35's last two local gaps on the preserved flight have competing ratios 3 and 4.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
