"""Transfer the archived round trips using only the original dispatches."""

from bisect import bisect_left
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
PARTNERS = R["PARTNERS"][1:]


def intake(word):
    # A receipt run is precisely one intake on this opening.
    received = np.flatnonzero((word & 7) >= 3)
    stops = np.r_[0, np.flatnonzero(np.diff(received) > 1)+1, len(received)]
    assert 1 <= np.diff(stops).min() and np.diff(stops).max() <= 3
    return [(a+1, b) for a, b in zip(stops[:-1].tolist(), stops[1:].tolist())
            for _ in range(a, b)]


def delivered(paths, labels, receiver):
    return [labels[paths.paid[paths.start[receiver]+k]]
            for k in range(1, len(paths.slots[receiver])+1)]


def forecast(post, interval, threshold, position):
    """First qualifying receipt, then its reversed rank and full possible span."""
    a, b = interval[position-1]
    hit = [m >= threshold for m in post[a-1:b]]
    assert a+hit.index(True) == position and 1 <= len(hit) <= 3
    return a+hit[::-1].index(True), a, a+hit.count(False)


def prepare():
    prior = json.loads((HERE / "results.json").read_bytes())[0]
    bank = R["acquire"](1477, False)
    assert sha256(bank.tape).hexdigest() == prior["tape_sha256"]
    books = {int(u): R["journal"](bank.a, u, bank.words(u))
             for u in np.flatnonzero(bank.a.active)}
    paths = R["Paths"](books, bank.a)
    outward = paths.marks(0)
    own = intake(bank.words(0))
    answer = {}
    for x in PARTNERS:
        peer = intake(bank.words(x))
        back = paths.marks(x)
        home, away = paths.row(back, 0), paths.row(outward, x)
        p, q = delivered(paths, outward, x), delivered(paths, back, 0)
        rows = []
        for s in range(61, 3400):
            m = bisect_left(away, s) + 1
            j = bisect_left(home, m) + 1
            if j > 3399:
                continue
            new_m, _, _ = forecast(p, peer, s, m)
            # Nothing was exported partway through that partner intake.
            lo, hi = peer[m-1]
            assert bisect_left(home, lo) == bisect_left(home, hi) == j-1
            assert not any(lo <= k < hi for k in q[own[j-1][0]-1:own[j-1][1]])
            new_j, low, high = forecast(q, own, new_m, j)
            rows.append((s, m, j, new_m, new_j, low, high, own[j-1], peer[m-1]))
        assert len(rows) == prior["window"][str(x)]["calls"]
        answer[x] = rows
    assert sum(map(len, answer.values())) == 26608
    return answer, {u: bank.a.priority[u].tolist() for u in (0, *PARTNERS)}


def run():
    predictions, priority = prepare()
    print("Reserved", sum(map(len, predictions.values())), "turns and returns", flush=True)
    trial = R["acquire"](1477, True)
    for x, slots in priority.items():
        assert [v for v in slots if v >= 0][::-1] == [v for v in trial.a.priority[x] if v >= 0]
    spans, changes = Counter(), Counter()
    summary = {"reversed_tape": sha256(trial.tape).hexdigest(), "partners": {}}
    intervals = intake(trial.words(0))
    for x, rows in predictions.items():
        home, away = R["matched"](trial, x)
        tally = Counter()
        peer = intake(trial.words(x))
        for s, m, j, new_m, new_j, lo, hi, block, turning in rows:
            turn = bisect_left(away, s)+1
            arrival = bisect_left(home, turn)+1
            assert (turn, arrival) == (new_m, new_j)
            assert peer[turn-1] == turning
            assert intervals[arrival-1] == block and lo <= arrival <= hi
            spans[hi-lo+1] += 1
            changes[arrival-j] += 1
            tally["calls"] += 1
            tally["turn_changed"] += int(turn != m)
            tally["arrival_changed"] += int(arrival != j)
            tally["crossed_3399"] += int(arrival > 3399)
            if s == 2437:
                tally["example"] = [m, new_m, j, new_j, lo, hi]
        summary["partners"][x] = dict(tally)
        print(x, dict(tally), flush=True)
    summary.update(possible=dict(spans), shift=dict(changes))
    print("Possible receipts", spans, "shift", changes)
    return json.dumps(summary, indent=2, sort_keys=True)+"\n"


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record writes a new archive.")
    raw = run()
    path = HERE / "reorder.json"
    if sys.argv[1:]:
        with path.open("x") as f:
            f.write(raw)
    assert raw == path.read_text()
