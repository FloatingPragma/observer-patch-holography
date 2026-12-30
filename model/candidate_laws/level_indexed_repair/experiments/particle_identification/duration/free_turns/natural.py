"""Predict the first intake of a two-grant launch from single-grant books."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
SRC = (HERE.parents[1] / "energy/rest_pair/outlet_calibration"
       / "reciprocal_bonds/extended_pickup/clock/free_return/recurrence")


def forecast(paths, u, doors, sink, priority):
    """No joint-release readings. Return forecast and whether the arms stayed separate."""
    left = paths[u][1]
    right = doors[(doors.index(left)+1) % 3]
    if sink in (left, right):
        return "collector", None
    arms = (paths[left], paths[right])
    ends = [t.index(u) if u in t else None for t in arms]
    if not any(ends):
        return "absent", None
    end = min(j for j in ends if j is not None)
    a, b = arms
    crossed = set(a[:end]).intersection(b[:end]) - {sink}
    arrivals = [t[end-1] for t, j in zip(arms, ends) if j == end]
    return "crossed" if crossed else "clear", sorted(arrivals, key=priority.index)


def score(data, earlier):
    sink, doors, priority = data["sink"], data["near"], data["priority"]
    cases = data["trials"]
    chart = {u: [[v if v != sink else -1 for v in doors[u]], priority[u]]
             for u in range(sink) if (f"{u}/1" if earlier else str(u)) in cases}
    paths, counts = {}, Counter()
    for u in chart:
        logs = cases[f"{u}/1"]["books"] if earlier else cases[str(u)]["single"]
        stripped = {k: bytes(op % 8 for op in bytes.fromhex(raw)).hex()
                    for k, raw in logs.items()}
        path = R["follow"](chart, stripped, u)
        assert path[-1] == -1
        paths[u] = path[:-1] + [sink]
    for u in chart:
        scope, guess = forecast(paths, u, doors[u], sink, priority[u])
        raw = cases[f"{u}/2"]["books"][str(u)] if earlier else cases[str(u)]["double"]
        events = [op % 8 for op in bytes.fromhex(raw)]
        assert len(events) >= 2 and events[0] < 3 and events[1] == (events[0]+1) % 3
        assert doors[u][events[0]] == paths[u][1]
        answer = [priority[u][op-3] for op in events[2:4] if op >= 3]
        counts[scope] += 1
        if guess is None:
            counts["outside with reply"] += bool(answer)
        elif scope == "clear":
            assert guess == answer
            counts["paired"] += len(answer) == 2
        elif guess != answer:
            counts["wrong if included"] += 1
    print(dict(counts))
    return counts


def main():
    old = R["load"](SRC / "spheres.json.gz",
                    "db4ffbecda99211f14b5af181bf21d672a7ec8127fc0c4199628e72ad56c22d6")
    fresh = R["load"]("transfer.json.gz", "08d415eb75146d204a45eedda1ecba7acc85a908fdb401a53d4e6e2c1ebbcb35")
    for level in ("0", "1"):
        score(old[level], True)
    return [score(fresh[seed], False) for seed in ("1477", "2026")]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
