"""All orders of complete intermediate face repair on the 8 to 18 probe.

The independent contact decoder and path masses are in check.py. Here a
path is held fixed only through its consecutive paid moves. Between moves
probe the faces until the receipts certify a complete stable pass. Never
pay a released face to the moving sign. Read its final price immediately.
"""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import pairwise
import json
from pathlib import Path

from ..writer import paths, check

transfers = paths.field


EXAMPLE = (8, 3, 4, 7, 17, 12, 13, 18)
DETOUR = (8, 17, 7, 16, 6, 15, 5, 19, 9, 18)
TREES = 5_184_000


def solver(cycles):
    """Enumerate every terminal record reachable under face questions alone."""

    @cache
    def steps(field):
        out = []
        for face, row in enumerate(cycles):
            d = sum(field[i] * s for i, s in row)
            if abs(d) <= 2:
                continue
            successor = list(field)
            for i, s in row:
                successor[i] -= s if d > 0 else -s
            bill = sum(field[i] ** 2 - successor[i] ** 2 for i, _ in row)
            assert bill == 2 * abs(d) - 5 > 0
            out.append((face, tuple(successor)))
        return tuple(out)

    @cache
    def stable(field):
        options = steps(field)
        if not options:
            return frozenset([field])
        return frozenset(v for _, successor in options for v in stable(successor))

    return steps, stable


def probe(path, sign, initial, edges, steps, stable, bounds):
    """Return the exact possible price losses of one moving probe in half units."""
    assert len(set(path)) == len(path) and (path[0], path[-1]) == (8, 18)
    frontier = {(initial, 0)}
    trace = []
    for a, b in pairwise(path):
        closing = b == 18
        edge = edges[min(a, b), max(a, b)]
        delta = sign if b < a else -sign
        next_states = set()
        for before, paid in frontier:
            price = 1 + 2 * delta * before[edge] - 2 * closing
            # Each sign reached the current home by the preceding transfer.
            # This step pays the same debit on each of the two carried prices.
            # An unvisited site had at least 32 after writing. Later face
            # approvals can only add to it. 8 starts untouched at >=38.
            assert 38 - (paid + price) >= 6 and 32 - price >= 6
            bounds["largest_debit"] = max(bounds["largest_debit"], price)
            bounds["largest_running_debit"] = max(
                bounds["largest_running_debit"], paid + price
            )
            current = list(before)
            current[edge] += delta
            current = tuple(current)
            reaches = [current] if closing else stable(current)
            next_states.update((record, paid + price) for record in reaches)
            if path in (EXAMPLE, DETOUR):
                # Here even the release sequence is forced. The final price
                # is reported before the last round of face questions.
                assert len(frontier) == 1 and len(reaches) == 1
                releases = []
                while not closing and steps(current):
                    ((face, current),) = steps(current)
                    releases.append(face)
                assert current in reaches
                trace.append(dict(arrival=b, price=price, releases=releases))
        frontier = next_states
    return {paid for _, paid in frontier}, trace


def compare(writer, initial, panel, edges, steps, stable):
    assert not steps(initial)
    stats = Counter()
    low = high = held = 0
    largest = Counter()
    minimum_away = 20
    minimum_clear = 20
    history = {}
    for path, weight in panel:
        plus, first = probe(path, 1, initial, edges, steps, stable, largest)
        minus, second = probe(path, -1, initial, edges, steps, stable, largest)
        # Include even independent face schedules for the opposite arms.
        a = min(plus) - max(minus)
        b = max(plus) - min(minus)
        assert a <= b
        low += weight * a
        high += weight * b
        direct = sum(initial[edges[e]] * t for e, t in transfers(path).items())
        held += weight * direct
        if a != b:
            stats["order_sensitive"] += weight
        if set(path).isdisjoint(writer):
            assert direct == 0
            stats["no_writer_home"] += weight
            if a > 0 or b < 0:
                stats["forced_response_away"] += weight
                minimum_away = min(minimum_away, len(path) - 1)
        if set(path).isdisjoint((0, 1, 2, 3, 4)) and writer == (2, 1, 0):
            stats["clear"] += weight
            if a > 0 or b < 0:
                stats["forced_clear"] += weight
                minimum_clear = min(minimum_clear, len(path) - 1)
        if path in (EXAMPLE, DETOUR):
            assert len(plus) == len(minus) == 1
            history["example" if path == EXAMPLE else "detour"] = dict(
                positive=first,
                negative=second,
                totals=[min(plus), min(minus)],
                contrast=str(Fraction(a, 4)),
            )
        if len(path) == 2:
            assert a == b == 0
    return dict(
        writer=list(writer),
        held=str(Fraction(held, TREES)),
        bounds=[str(Fraction(s, 4 * TREES)) for s in [low, high]],
        limits=dict(largest),
        order_sensitive_numerator=stats["order_sensitive"],
        off_writer_numerator=stats["no_writer_home"],
        forced_off_writer_numerator=stats["forced_response_away"],
        shortest_forced_away=minimum_away if minimum_away < 20 else None,
        **(
            dict(
                clear_face_0=stats["clear"],
                forced_clear_face_0=stats["forced_clear"],
                shortest_clear=minimum_clear,
            )
            if writer == (2, 1, 0)
            else {}
        ),
        **history,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Use Python without -O")
    _, C, _ = check.layout()
    contacts_list = paths.edges()
    edges = {e: i for i, e in enumerate(contacts_list)}
    cycles = [[(i, int(s)) for i, s in enumerate(col) if s] for col in C.T]
    faces = [{v for i, s in row for v in contacts_list[i]} for row in cycles]
    steps, stable = solver(cycles)

    def vector(path):
        flow = transfers(path)
        return tuple(flow.get(e, 0) for e in contacts_list)

    assert steps(vector((2, 3, 4, 0))) == ((0, vector((2, 1, 0))),)
    assert not steps(vector((2, 1, 0))) and not steps(vector((6, 15)))
    assert set((0, 1, 2)).issubset(faces[0])
    assert set(EXAMPLE).isdisjoint((0, 1, 2, 6, 15))
    assert set(DETOUR).isdisjoint(faces[0])
    panel = list(paths.routes(8, 18))
    assert len(panel) == 561 and sum(n for _, n in panel) == TREES
    out = {}
    for name, writer in (("near", (2, 1, 0)), ("remote", (6, 15)), ("blank", ())):
        out[name] = compare(writer, vector(writer), panel, edges, steps, stable)
    assert out["near"]["held"] == "-1/30" and Fraction(out["near"]["bounds"][0]) > 0
    assert out["remote"]["held"] == "1/30" and Fraction(out["remote"]["bounds"][1]) < 0
    assert out["blank"]["bounds"] == ["0", "0"]
    assert out["near"]["example"]["totals"] == [1, 3]
    assert out["near"]["shortest_forced_away"] == 7
    assert out["near"]["shortest_clear"] == 9
    assert out["near"]["detour"]["totals"] == [5, 7]
    assert out["blank"]["detour"]["totals"] == [7, 7]
    assert out["remote"]["detour"]["totals"] == [5, 5]
    assert (
        out["remote"]["example"]["totals"]
        == out["blank"]["example"]["totals"]
        == [1, 1]
    )
    return dict(
        paths=len(panel),
        denominator=TREES,
        example=list(EXAMPLE),
        detour=list(DETOUR),
        **out,
    )


if __name__ == "__main__":
    data = collect()
    output = Path(__file__).with_suffix(".json")
    if output.exists():
        assert data == json.loads(output.read_text())
    else:
        output.write_text(json.dumps(data, indent=2) + "\n")
    for k in ("near", "remote", "blank"):
        print(k, {i: v for i, v in data[k].items() if i not in ("example", "detour")})
