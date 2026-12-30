"""Replay common observer-clock tolerances from ordinary signed books."""

import gzip
import json
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PASSAGE = run_path(str(HERE.parent / "read.py"))
ORDER = run_path(str(HERE.parent / "clock_order.py"))["order"]
RATES = run_path(str(HERE / "rates.py"))
STOCK, _, ROSTER, _, _ = PASSAGE["PREP"]["survey"]()


def records(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def observation(record):
    _, _, sent, received = PASSAGE["decode"](record, STOCK, ROSTER)
    books = record["books"]
    return books, ORDER(books, sent, received)


def sqrt2_nonpositive(x, y):
    """Check x + y*sqrt(2) <= 0 by integer arithmetic."""
    if y == 0:
        return x <= 0
    if y > 0:
        return x < 0 and x*x >= 2*y*y
    return x <= 0 or x*x <= 2*y*y


def tolerance(books, links, rows, spread, rate):
    fits = RATES["dates_for"](books, links, spread, rate) is not None
    assert fits == RATES["fits"](rows, spread, rate)
    return fits


def main():
    training = records(HERE.parent / "books.json.gz")
    trained = [observation(r) for r in training.values()]
    original_pair = ((3, 1, 1), (1, 1, 3))
    winners = RATES["calendars"](trained)
    assert len(winners) == 40 and winners[0] == original_pair
    base_rows = set().union(*(RATES["cycles"](*o) for o in trained))
    # r < K and 2 < K*r. At r=K=sqrt(2) all closed inequalities hold.
    assert {(0, 1, 1, 0, 2), (2, 0, 0, 1, 2)} <= base_rows
    assert all(c+d > 0 and sqrt2_nonpositive(a-2*d, b-c)
               for a, b, c, d, _ in base_rows)

    data = records(HERE / "books.json.gz")
    repeats = {"35/1": "early", "35/2": "passage", "18/4": "late"}
    assert all(data[k] == training[v] for k, v in repeats.items())
    readings = {k: observation(rec) for k, rec in data.items()}
    rows = {k: RATES["cycles"](*o) for k, o in readings.items()}
    held = readings.keys() - repeats.keys()
    failed_weights = {k for k in held if not RATES["feasible_calendar"](
        *readings[k], dict(zip(RATES["HOMES"], original_pair)))}
    failed_tolerance = {k for k in held if not tolerance(
        *readings[k], rows[k], Fraction(3, 2), Fraction(7, 5))}
    assert len(held) == 60 and len(failed_weights) == 41 and failed_tolerance == {"7/1", "7/2"}
    pooled = set.union(*rows.values(), base_rows)
    assert {((35, 1), (18, 2)), ((18, 4), (35, 2)),
            ((35, 4), (18, 5))} <= readings["7/1"][1]
    assert {(0, 2, 1, 0, 2), (2, 0, 0, 1, 2)} <= rows["7/1"]
    assert all(c+d > 0 and a+b <= 2*(c+d) for a, b, c, d, _ in pooled)
    assert RATES["ratio_bounds"](pooled, Fraction(2)) == (Fraction(1), Fraction(1))
    assert not RATES["fits"](pooled, Fraction(2), Fraction(1))
    assert all(tolerance(*o, rows[k], Fraction(2001, 1000), Fraction(1))
               for k, o in readings.items())

    survivors = RATES["calendars"](trained + list(readings.values()))
    assert survivors == [((3, 2, 1), (1, 1, 4)), ((4, 2, 1), (2, 1, 4))]
    print("Held preparations: door calibration 19/60, variable-period forecast 58/60.")
    print("Common raw-credit spread has sharp infimum 2. Two fitted door calendars survive.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
