"""Predict the marks that the native two-reader channel can deliver to target 35."""

from collections import defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PASSIVE = run_path(str(HERE.parent / "read.py"))
SOURCE = run_path(str(HERE.parent / "source_control.py"))


def forecast():
    previous, sm = SOURCE["source_order"]()
    flight, fm, targets = PASSIVE["records"]()
    end = defaultdict(int)
    for u, i in previous:
        end[u] = max(end[u], i)
    def shift(e):
        return e[0], end[e[0]] + e[1]
    combined = {e: set(after) for e, after in previous.items()}
    for e, after in flight.items():
        u, n = e
        if n == 1 and end[u]:
            combined[u, end[u]].add(shift(e))
        combined[shift(e)] = {shift(x) for x in after}
    # The latest mark that has actually been delivered equals the largest local
    # peer credit prior to this receipt in the signed event order. A receipt at
    # the peer can reach this observer only along these actual transmissions.
    preds = defaultdict(list)
    for a, future in combined.items():
        for b in future:
            preds[b].append(a)
    def stamp(at, home):
        reached = set()
        stack = list(preds[shift(at)])
        while stack:
            page = stack.pop()
            if page not in reached:
                reached.add(page)
                stack.extend(preds[page])
        numbered = [*sm[home], *(shift(e) for e in fm[home])]
        return max((i for i, mark in enumerate(numbered, 1) if mark in reached), default=0)
    result = {}
    for peer in (52, 56):
        result[str(peer)] = {
            "peer_at_35": [stamp(e, peer) for e in fm[35]],
            "35_at_peer": [stamp(e, 35) for e in fm[peer]],
            "peer_before": len(sm[peer]),
            "35_before": len(sm[35]),
        }
    assert tuple(fm[35][-3:]) == targets
    return result


if __name__ == "__main__":
    import json
    import sys
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record freezes a new forecast.")
    result = json.dumps(forecast(), indent=2) + "\n"
    path = HERE / "forecast.json"
    if sys.argv[1:]:
        with path.open("x") as f:
            f.write(result)
    assert path.read_text() == result
    print(result)
