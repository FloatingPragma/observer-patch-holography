"""Find independent physical paths between two common timing stations."""

from collections import deque
from functools import cache
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from acquire import fixture, whole  # noqa: E402


def exact(start, first, length, forbidden, finish=None):
    def allowed(u):
        return u not in forbidden and not whole.drain(u // 2)

    bounds = {}
    if finish is not None:
        bounds[finish] = 0
        todo = deque([finish])
        while todo:
            u = todo.popleft()
            if bounds[u] == length:
                continue
            for v in whole.chart(u):
                if v not in bounds and allowed(v):
                    bounds[v] = 1 + bounds[u]
                    todo.append(v)

    def visit(path):
        left = length - len(path) + 1
        if not left:
            if finish is None or path[-1] == finish:
                yield tuple(path)
            return
        if finish is not None and (
            path[-1] == finish or bounds.get(path[-1], length + 1) > left
        ):
            return
        for v in sorted(whole.chart(path[-1])):
            if v not in path and allowed(v):
                yield from visit([*path, v])

    if allowed(first):
        yield from visit([start, first])


@cache
def rail(port):
    g, used, _ = fixture(2000)
    # The two optional long-beam leads never pay in the selected short-beam trials.
    busy = used - {
        v[k] for v in g["ports"].values() for k in ("longVia", "longDonor") if k in v
    }
    trap = g["ports"][port]["trap"]
    origin = g["ports"][port]["gate"]
    at = whole.chart(trap)
    h = at[(at.index(origin) - 1) % 3]
    dump = at[(at.index(origin) + 1) % 3]
    exits = whole.chart(h)
    s, p = (exits[(exits.index(trap) + i) % 3] for i in (1, 2))
    blocked = busy | {h, dump}
    # At all three arms the eight-link science path that permits both four-
    # and six-link references has no separate eight-link reference. Ten
    # lies between the ordinary and slow science times in contact units.
    lengths = (4, 6, 10, 12, 18, 24, 26)
    for signal in exact(h, s, 8, blocked | {p}):
        f = signal[-1]
        if f in blocked:
            continue
        first = next(exact(h, p, 4, blocked | set(signal[1:-1]), f), None)
        if first is None:
            continue
        # Select a longer science control sharing both endpoints. Its only
        # common stations with the shortest reference can be H and F.
        for slow in exact(h, s, 12, blocked | set(first[1:-1]), f):
            keep = blocked | set(signal[1:-1]) | set(slow[1:-1])
            paths = {n: next(exact(h, p, n, keep, f), None) for n in lengths}
            if all(paths.values()):
                assert at[(at.index(dump) + 1) % 3] == h
                assert exits[(exits.index(p) + 1) % 3] == trap
                for route in (signal, slow, *paths.values()):
                    assert route[0] == h and route[-1] == f
                    assert len(route) == len(set(route))
                    assert not set(route[1:]) & (busy | {dump, h})
                    assert all(
                        v in whole.chart(u) and u in whole.chart(v)
                        for u, v in zip(route, route[1:])
                    )
                    assert all(not whole.drain(u // 2) for u in route)
                for length, path in paths.items():
                    assert len(path) - 1 == length
                    assert set(path) & (set(signal) | set(slow)) == {h, f}
                return dict(
                    trap=trap,
                    gate=h,
                    dump=dump,
                    finish=f,
                    signal=signal,
                    slow=slow,
                    pilots=paths,
                )
    raise ValueError("No complete timing panel on this arm.")


if __name__ == "__main__":
    for port in (0, 2, 4):
        g = rail(port)
        print(
            port,
            "gate",
            g["gate"],
            "finish",
            g["finish"],
            "science",
            len(g["signal"]) - 1,
            len(g["slow"]) - 1,
            "pilots",
            tuple(g["pilots"]),
        )
