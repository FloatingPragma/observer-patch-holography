"""Check the publicly held third catch by its signed diversion and two receiving standards."""

from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
A, C, D, E, CREW = (R[k] for k in ("A", "C", "D", "E", "CREW"))


def signed(path, roster):
    tapes = defaultdict(bytearray)
    for u, v in zip(path, path[1:]):
        tapes[str(u)].append(roster[u][0].index(v))
        tapes[str(v)].append(3 + roster[v][1].index(u))
    return {u: b.hex() for u, b in tapes.items()}


def check(row, comparison, previous, stop=C):
    roster = {int(u): c for u, c in comparison["roster"].items()}
    exits, values = R["interfaces"](roster)
    fullchart = {int(u): c for u, c in previous["roster"].items()} | roster
    short = (32676891, A)
    pipeline = (*short, 32676893, 32676868, C)
    long = pipeline[: pipeline.index(stop) + 1]
    assert set(row["fill"]) == (set(comparison["fill"]) - {A}) | {stop}
    totals = {}
    for name, current in row["cases"].items():
        assert name in ("blank", "diverted", "refill")
        prior = previous["tests"]["flight"]["A" if name == "diverted" else ""]
        assert current["inbound"] == prior["capture"]
        assert current["probe"] == signed(
            long if name == "diverted" else short, fullchart
        )
        initial = R["survey"](current["start"], roster)
        stock = dict.fromkeys(CREW, 1)
        if name != "blank":
            stock[stop] += 1
        final, counts = R["clearance"](
            current["observations"], initial, stock, roster, exits
        )
        assert final == R["survey"](current["final"], roster)
        for u, h in values.items():
            equivalent = counts[u] + R["correction"](h, roster, initial, final)
            assert equivalent == (0 if name == "blank" else h[stop])
        totals[name] = (counts[D], counts[E])
    source = R["survey"](row["cases"]["blank"]["final"], roster)
    start, _ = R["clearance"](
        row["warm"], source, dict.fromkeys(CREW, 4), roster, exits
    )
    assert start == R["survey"](row["start"], roster)
    stock = dict.fromkeys(CREW, 1)
    stock[stop] += 4032
    end, counts = R["clearance"](row["repeat"], start, stock, roster, exits)
    assert end == start == R["survey"](row["final"], roster)
    assert all(counts[u] == 4032 * h[stop] for u, h in values.items())
    assert sum(counts.values()) == 4032
    return totals, counts


def measure():
    previous = R["load"](HERE.parent / "reset.json.gz")
    reference = R["load"](HERE / "books.json.gz")
    held = R["load"](HERE / "third.json.gz")
    assert held.keys() == reference.keys() == {"0/0", "0/1", "1/0", "1/1"}
    outcomes = [
        check(trial, reference[k], previous[int(k[0])]) for k, trial in held.items()
    ]
    assert all(answer == outcomes[0] for answer in outcomes)
    return outcomes[0]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    singles, counts = measure()
    assert (counts[D], counts[E]) == (882, 840)
    assert (counts[D], counts[E]) != (672, 384)  # published prediction for 32676871
    print("Single raw receiver counts (D,E):", singles)
    print(
        "4032 C admissions give",
        counts[D],
        counts[E],
        "restored receipts, and normalized ratios",
        F(counts[D], 84),
        F(counts[E], 48),
    )
