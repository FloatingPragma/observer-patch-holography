"""Predict the only available remote-sign channel and locate it in the paid books."""

from collections import deque
from fractions import Fraction
from functools import cache
import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
PARTICLES = next(p for p in HERE.parents if p.name == "particle_identification")
LAWS = next(p for p in HERE.parents if p.name == "candidate_laws")
sys.path.insert(0, str(PARTICLES))
from sphere202 import peers  # noqa: E402
from levels import protected  # noqa: E402

SOURCE, RECEIVER = 1940, 160


def distance(start, matches):
    todo = deque([(start, 0)])
    visited = {start}
    while todo:
        u, n = todo.popleft()
        if matches(u):
            return n
        if u // 2 % 257 != 139:
            for v in peers(u):
                if v not in visited:
                    visited.add(v)
                    todo.append((v, n + 1))
    raise AssertionError("No path to endpoint")


@cache
def possible(stage, u, v):
    """The value on a completed stage when the only opening author is +1 at 1940."""
    if u // 2 % 257 == 139:
        return None
    if stage == 0:
        assert not u % 2
        return Fraction(u == SOURCE)
    values = [possible(stage - 1, w, u) for w in peers(u)]
    if None in values:
        return None
    memory = possible(stage - 2, u, v) if stage >= 2 else 0
    direct = values[peers(u).index(v)] if u % 2 else 0
    return memory + direct - sum(values) / 3


def run():
    assert all(home % 257 != 139 for home in protected(202))
    library = runpy.run_path(str(LAWS / "signed_returns/replay.py"))
    native = runpy.run_path(str(PARTICLES / "photon/resonance/inquiry/read.py"))
    remote_value = Fraction(-5, 59049)
    distances, nonzero = {}, []
    for u in peers(RECEIVER):
        d = distance(u, lambda v: v // 2 % 257 == 139)
        distances[u] = (distance(u, lambda v: v == SOURCE), d)
        cut = d if d % 2 else d + 1
        assert possible(cut, u, RECEIVER) is None
        for stage in range(1, cut, 2):
            possible_value = possible(stage, u, RECEIVER)
            assert possible_value is not None
            if possible_value:
                nonzero.append((u, stage, possible_value))
    assert distances == {417: (13, 10), 167: (13, 12), 1601: (11, 12)}
    assert nonzero == [(1601, 11, remote_value)]
    with gzip.open(HERE / "books.json.gz", "rt") as stream:
        data = json.load(stream)
    with gzip.open(HERE.parents[1] / "books.json.gz", "rt") as stream:
        previous = json.load(stream)["capture"]
    near = {int(u): row for u, row in data["rosters"].items()}
    assert all(tuple(row) == peers(u) for u, row in near.items())
    for label, arm in data["arms"].items():
        genuine = label == "flight"
        assert arm["capture"] == previous[f"2/1/{int(genuine)}"]
        assert (str(SOURCE) in arm["capture"]) == genuine
        native["book"](arm["capture"], data["rosters"])
        native["prefix"](arm["capture"], arm["query"])
        native["book"](arm["query"], data["rosters"])
        books = {int(u): bytes.fromhex(word) for u, word in arm["query"].items()}
        first_issue = next(i for i, w in enumerate(books[SOURCE]) if w < 3)
        assert first_issue == (0 if genuine else 1)
        assert sum(w >= 3 for w in books[SOURCE][:first_issue]) == first_issue
        assert near[SOURCE][books[SOURCE][first_issue]] == 2035
        slots = {u: sorted(v for v in near[u] if v // 2 % 257 != 139) for u in books}
        index = library["locations"](near, slots, books)
        clocks = [slots[RECEIVER][word - 3] for word in books[RECEIVER] if word >= 3]
        assert len(clocks) == 250 and clocks[0] == 417 and clocks[146] == 1601
        for sign in (1, -1, 0):
            answers = library["solve"](near, books, index, {SOURCE: sign})
            received = sorted(
                (tick, u, ordinal, issue, q)
                for (u, dst, ordinal), (issue, tick, q) in answers.items()
                if dst == RECEIVER
            )
            assert len(received) == 17
            assert all(clocks[tick - 1] == u for tick, u, *_ in received)
            assert [(tick, u, q) for tick, u, _, _, q in received if q] == (
                [(147, 1601, sign * remote_value)] if sign else []
            )
            witness = next(row for row in received if row[0] == 147)
            assert witness[2:4] == (49, 147)
            if sign == 1:
                print(
                    f"{label}: 1601→160, ordinal {witness[2]}, payer credit {witness[3]}, receipt credit 147, value {witness[4]}"
                )
        near_source = library["solve"](near, books, index, {320: 1})
        first = min(
            (tick, q)
            for (u, v, _), (_, tick, q) in near_source.items()
            if (u, v) == (417, 160)
        )
        assert first == (12 if genuine else 10, Fraction(-1, 3))
    print(
        "Through credit 250 both arms have 17 reports. Only the stage-11 report carries the remote sign."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run()
