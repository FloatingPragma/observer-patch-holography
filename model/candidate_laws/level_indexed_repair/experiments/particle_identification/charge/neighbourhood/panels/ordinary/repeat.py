"""Ordinary continuations from the surveyed bank, with no intermediate cuts."""

from collections import Counter
import argparse
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import collect  # noqa: E402
from standard import trials  # noqa: E402


def measure(case, reverse):
    _, graph, bank, reports = collect.surveyed(case["level"], case["varied"], reverse)
    assert graph == {int(u): row for u, row in case["graph"].items()}
    assert reports == case["reports"]
    outlets = [u for u, row in graph.items() if None in row]
    start = bank.credit + bank.debit
    saved = []
    baseline = None
    for copies, extra in trials(graph, case["level"]):
        grants = Counter({u: copies for u in outlets}) + Counter(extra)
        run = collect.sphere.reserve(bank, grants)
        collect.sphere.advance_reserved(run, grants, reverse=reverse)
        assert run.settled
        if case["level"] == 1 and (copies, extra) in ((1, ()), (0, (0, 0))):
            # Follow-up to the equal-count control. Include every field the
            # standard journal API returns, even the history before the test.
            pair = (8, 1) if case["varied"] else (2, 1)
            books = [list(run.journal(u)) for u in pair]
            if copies == 1:
                baseline = books
            else:
                assert all((x == y) == case["varied"]
                           for x, y in zip(books, baseline, strict=True))
        local = []
        for u in sorted(graph):
            # Put incoming doors in the same chart as outgoing doors.
            word = (run.words(u)[int(start[u]):] & 7).tobytes()
            if word:
                row = graph[u]
                table = [3 + row.index(int(v)) if v >= 0 else 6 for v in run.priority[u]]
                assert max(word) < 6
                word = word.translate(bytes.maketrans(bytes([3, 4, 5]), bytes(table)))
                assert max(word) < 6
            local.append(word.hex())
        saved.append(local)
    return saved


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    readings = []
    for case in collect.infer.book(HERE / "spheres.json.gz"):
        data = measure(case, False)
        assert data == measure(case, True)
        readings.append(data)
        print(case["level"], case["varied"], len(data), flush=True)
    collect.save("standards", readings, args.record)
