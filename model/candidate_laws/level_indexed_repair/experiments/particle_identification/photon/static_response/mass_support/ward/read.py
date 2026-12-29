"""Recover both arms of a unit circulation from timed, bilateral single-release books."""

from collections import Counter, defaultdict
from itertools import pairwise, product
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
EXP = HERE.parent / "one_grant"
ONE = run_path(str(EXP / "read.py"))


def incidence(path):
    """Six clockwise bonds on the ring followed by its six outward bonds."""
    current = [0] * 12
    for u, v in pairwise(path):
        if v == u + 6:
            current[6 + u] += 1
        elif v == (u + 1) % 6:
            current[u] += 1
        else:
            assert v == (u - 1) % 6
            current[v] -= 1
    return tuple(current)


def boundary(current):
    tail = [current[(u - 1) % 6] - current[u] - current[6 + u] for u in range(6)]
    return tail + list(current[6:])


def check(level):
    data = json.loads(gzip.decompress((EXP / f"level{level}.json.gz").read_bytes()))
    decoded = [ONE["book"](w, data["chart"], data["ticks"]) for w in data["books"]]
    openings = ONE["roots"]()
    arms = {}
    per_date = defaultdict(Counter)
    for opening, source in product(range(len(openings)), range(6)):
        per_schedule = {}
        for schedule, ids in data["runs"].items():
            slot = ids[6 * opening + source]
            hist, date = decoded[slot]
            _, path = ONE["strand"](hist, openings[opening], source)
            for step, station in enumerate(path[1:], start=1):
                current = incidence(path[: step + 1])
                assert boundary(current) == [
                    int(u == station) - int(u == source) for u in range(12)
                ]
            if date is not None:
                per_schedule[schedule] = (path, date, data["books"][slot][6])
        if per_schedule:
            assert set(per_schedule) == {"science-first", "clock-first", "divided"}
            paths = {v[0] for v in per_schedule.values()}
            (path,) = paths
            assert path[-1] == 6
            arms[source, opening] = per_schedule
            _, date, _ = per_schedule["science-first"]
            winding_sum = sum(incidence(path)[:6])
            per_date[source, date][winding_sum] += 1

    # All ambiguous winding bins on the full-turn appointment, including those
    # where a different path with the same winding reaches the same receiver.
    amb = {k: dict(c) for k, c in per_date.items() if len(c) > 1}
    assert amb == {(3, 4): {-3: 8, 3: 3}, (4, 5): {-4: 3, 2: 8}, (5, 6): {-5: 1, 1: 8}}
    for src, lo, hi in ((3, 236, 244), (4, 233, 241), (5, 232, 240)):
        assert [i for i in range(6) if openings[lo][i] != openings[hi][i]] == [3]
        for schedule in data["runs"]:
            left, right = (arms[src, k][schedule] for k in (lo, hi))
            # Same arrival date and every byte of the final catcher's local book.
            assert left[1:] == right[1:]
            a, b = map(incidence, (left[0], right[0]))
            delta = tuple(v - u for u, v in zip(a, b))
            assert delta == (1,) * 6 + (0,) * 6 and boundary(delta) == [0] * 12
            # A wrong comparison missing the common last delivery now responds
            # to a pure gradient localized at the catcher.
            assert boundary(incidence(right[0][:-1])) != boundary(a)

    for schedule in data["runs"]:
        left, right = (arms[5, k][schedule] for k in (146, 240))
        assert left[1:] == right[1:] and left[0] != right[0]
        assert incidence(left[0]) == incidence(right[0])
    return amb


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    assert check(202) == check(1)
    print(
        "Three electrically uncalibrated unit cycles, on the same local arrival words at every cadence."
    )
    print("A changed interior route with zero circulation passes the matched control.")
