"""One purchase per ordinary settlement, with no external clock or withdrawal."""

from itertools import permutations
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
A = LAB["A"]
PLAN = run_path(str(HERE / "paired_plan.py"))
NATIVE = (41, 43, 93)


def buy(start, grants, reverse):
    after = A["reserve"](start, grants)
    A["advance_reserved"](after, grants, reverse=reverse)
    assert after.settled and not after.remaining
    cut = start.debit + start.credit
    touched = np.flatnonzero(after.credit + after.debit != cut)
    words = {str(h): after.words(h)[cut[h]:].tobytes().hex() for h in touched}
    return after, words


def opening(chart, reverse):
    mesh = A["prepare"](202, seed=2026)
    for h, doors in run_path(str(HERE / "weigh.py"))["EXTRA"].items():
        assert list(mesh.near[h]) == doors and list(mesh.priority[h]) == sorted(doors)
    assert tuple(mesh.priority[64]) == NATIVE
    mesh.priority[64] = chart
    mesh.stock[:] = 0
    mesh.stock[list(A["layers"](mesh))] = 1
    mesh.mask[:] = 0
    base = A["Settlement"](mesh).advance(reverse=reverse)
    return buy(base, {3: 96}, reverse)


def probe(base, left, right, reverse):
    ready, flight = buy(base, {left: 1, right: 1}, reverse)
    row = {"flight": flight}
    for target in (43, 93):
        row[str(target)] = [buy(ready, {target: n}, reverse)[1] for n in (1, 2)]
    row["clock"] = buy(ready, {24: 6, 126: 7, 41: 9}, reverse)[1]
    return row


def trial(source, sequence, reverse):
    prep = []
    for h in sequence:
        source, paid = buy(source, {h: 1}, reverse)
        prep.append(paid)
    row = {"prep": prep}
    for left in ((2, 103, 43) if len(sequence) == 1 else (2, 103)):
        for right in (93, 45):
            row[f"{left}/{right}"] = probe(source, left, right, reverse)
    return row


def run(chart, cases, books):
    starts = []
    for reverse in (False, True):
        start, source = opening(chart, reverse)
        # One pre-existing receipt from 41 changes its slot with the chart.
        assert books["64"] == "03"
        assert source == books | {"64": bytes([3+chart.index(41)]).hex()}
        starts.append(start)
    trials = {}
    for i, sequence in enumerate(cases, 1):
        row = trial(starts[0], sequence, False)
        assert row == trial(starts[1], sequence, True)
        trials["/".join(map(str, sequence))] = row
        if not i % 50:
            print(i, "matching purchase sequences", flush=True)
    return {"source": source, "trials": trials}


def main(record):
    books, cases = PLAN["passages"]()
    data = {}
    for chart in permutations(NATIVE):
        data["/".join(map(str, chart))] = run(chart, cases if chart == NATIVE else [(77,)], books)
    LAB["save"](HERE / "capture.json.gz", data, record)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions and run without arguments.")
    main(bool(sys.argv[1:]))
