"""Pulse dates on the seven signed histories, plus a strict calibration witness."""

from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SEVEN = run_path(str(HERE / "seven.py"))
# Index by local station. Only the report AT the indicated receipt is used.
CODES = ({135: 150, 132: 147, 129: 144}, {132: 150, 135: 147, 141: 144})
CUT = (15, 16)
END = (-1, 0, 0)


def dates(side, incoming, stops):
    """A local counter. No future count, grant, purchase delimiter or reply."""
    for j, report in enumerate(incoming, 1):
        if j == CUT[side]:
            r = CODES[side][report]
            n = (198, r)[side]
            yield r
        if j >= CUT[side] and j % n == 0 and j // n - 2 in stops:
            yield j


def node(side, j, r):
    if j == (198, r)[side]:
        return END
    # Even the date of the identifying receipt is fixed before its arrival.
    return side, j, 0 if j <= CUT[side] else r


def relative(start, laps):
    for i, (_, reports) in enumerate(laps):
        yield tuple(
            tuple(k - start[1 - side] - i * len(reports[1 - side]) for k in row)
            for side, row in enumerate(reports)
        )


def constraints(reports):
    r = len(reports[1])
    for side, marks in enumerate(reports):
        for j, other in enumerate(marks, 1):
            target = node(side, j, r)
            if j > 1:
                yield node(side, j - 1, r), target
            assert -len(reports[1 - side]) < other <= len(reports[1 - side])
            if other > 0:
                yield node(1 - side, other, r), target


def check():
    rows = SEVEN["S"]["T"]["READ"](HERE / "seven.json.gz", SEVEN["DIGEST"])
    assert len(rows) == 2
    for rev, (key, *trials) in enumerate(rows):
        assert key == [bool(rev), 0, 0, 0, 113, 118]
        graph = TopologicalSorter()
        all_edges = set()
        prefixes = [[], []]
        for trial, expected in zip(
            trials, (150, 147, 147, 144, 144, 144, 144), strict=True
        ):
            (_, start, *laps), _ = trial
            assert start == [121, 122] and len(laps) == 104
            for i in (0, 1):
                prefix = laps[0][1][i][: CUT[i]]
                prefixes[i].append(prefix)
                incoming = (v for _, pair in laps for v in pair[i])
                stops = tuple(range(101))
                r, *triggers = dates(i, incoming, stops)
                assert r == expected
                assert triggers == [(j + 2) * (198, r)[i] for j in stops]
            first, *rest = relative(start, laps)
            assert len(set(rest)) == 1
            for reports in [first, *rest]:
                assert tuple(map(len, reports)) == (198, r)
                all_edges.update(constraints(reports))
            if expected == 150:
                assert rest[0][0][193] == 148
            elif expected == 147:
                assert rest[0][1][146] == 194
        for a, b in all_edges:
            graph.add(b, a)
        times = {n: j for j, n in enumerate(graph.static_order(), 1)}
        assert times[END] == len(times) == 968
        assert all(times[a] < times[b] for a, b in all_edges)
        for i in (0, 1):
            a, b, *_, z, _ = prefixes[i]
            assert a[:-1] == b[:-1] and a[-1] != b[-1]
            assert (
                next(j for j, (x, y) in enumerate(zip(a, z), 1) if x != y)
                == (12, 10)[i]
            )
            first, sixth = (
                SEVEN["event"](trials[j][0][2][0], (19, 40)[i]) for j in (0, 5)
            )
            assert len(sixth) == (396, 288)[i] and first.startswith(sixth)
        print(
            "Reverse priority",
            bool(rev),
            "7 pairs of pulse trains, strict calendar",
            len(times),
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
