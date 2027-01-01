"""Four new comparisons on the survey circuit, with each order and its reverse."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PREFIX = (
    0, 7, 7, 33, 0, 0, 33, 7, 65, 0, 7, 65, 33, 0, 0, 0, 0, 0, 0, 0,
    0, 33, 7, 65, 0, 7, 65, 33, 0, 0, 7, 7, 33, 33, 0, 33, 7, 0, 65,
    0, 7, 33, 0, 7, 0, 33, 65, 65, 33, 0, 0, 0, 7, 0, 33, 65,
)
STOPS = ((4, 10), (19, 25), (34, 40), (47, 53))
WIDTHS = (5, 5, 3, 3)


def plans():
    f = run_path(str(HERE / "forecast.py"))
    _, move, routes, states, last = f["Q"]["census"]()
    base = f["cycle"](move, states, list(PREFIX), [3] * 4)
    counter, _, _ = f["analyze"](base, move, routes, last)
    assert len(base) == 648 and len(counter) == 216 and set(counter.values()) == {3}
    programs = [base]
    for (i, j), w in zip(STOPS, WIDTHS, strict=True):
        for a, b in ((i, j), (j, i)):
            trial = base.copy()
            trial[a : a + w] = base[b : b + w]
            assert Counter(trial) == Counter(base)
            programs.append(trial)
    return programs


def acquire():
    bank = run_path(str(HERE / "acquire.py"))["BANK"]
    return [bank["acquire"]([*bank["F"]["WARM"], *p]) for p in plans()]
