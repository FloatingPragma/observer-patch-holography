"""Compare actual signed seam traffic, two outlet books and a held boundary change."""

from collections import Counter
from fractions import Fraction as F
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
STATIC = HERE.parents[1]
CHARGE = STATIC.parents[1] / "charge"
BASE = run_path(str(STATIC / "read.py"))
SINES = ((0, 1, 1, 0, -1, -1), (0, 1, -1, 0, 1, -1))


def load(path):
    with gzip.open(path, "rt") as f:
        return json.load(f)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def columns(paths, response, q):
    currents = {}
    for mount, matrix in response.items():
        counts = []
        for src in range(6):
            trains = paths[f"{mount}/{src}"]
            events = Counter((u, v) for path in trains for u, v in zip(path, path[1:]))
            forward = [events[j, (j + 1) % 6] for j in range(6)]
            reverse = [events[(j + 1) % 6, j] for j in range(6)]
            signed = sum(
                q[(j + 1) % 6] * forward[j] - q[j] * reverse[j] for j in range(6)
            )
            paid = [events[j, j + 6] for j in range(6)]
            assert all(paid[j] == forward[j] == reverse[j - 1] for j in range(6))
            assert signed == 2 * (paid[2] - paid[4])
            assert [F(n, len(trains)) for n in paid] == [row[src] for row in matrix]
            counts.append(F(signed, len(trains)))
        currents[mount] = counts
    return currents


def circular_source(q):
    data = load(HERE.parent / "one_grant/solenoidal/books.json.gz")
    chart = data["chart"]
    arms = []
    for group in data["ensemble"]:
        traffic = Counter()
        for shot in group:
            paid, got = Counter(), Counter()
            for u, stream in shot["closing"]:
                for op in bytes.fromhex(stream):
                    assert 0 <= op < 6
                    if op < 3:
                        paid[u, chart[u][0][op]] += 1
                    else:
                        got[chart[u][1][op - 3], u] += 1
            assert got == paid
            traffic.update(paid)
        arms.append(traffic)
    a, b = arms
    diff = {edge: a[edge] - b[edge] for edge in a.keys() | b.keys()}
    total_activity = []
    for j in range(6):
        v = (j + 1) % 6
        fwd, back = diff.get((j, v), 0), diff.get((v, j), 0)
        assert fwd == back and q[v] * fwd - q[j] * back == 1
        total_activity.append(fwd + back)
    caught = [diff.get((j, j + 6), 0) for j in range(6)]
    assert caught == [0] * 6 and all(dot(s, caught) == 0 for s in SINES)
    assert total_activity == [-2, 2, 2, -2, -2, 2]
    return total_activity


def main():
    static = load(STATIC / "books.json.gz")
    shifted = load(HERE / "moved.json.gz")
    assert all(static[k] == shifted[k] for k in ("sites", "chart", "initial"))
    charge, _ = run_path(str(CHARGE / "read.py"))["calibrate"](
        load(CHARGE / "books.json.gz")
    )
    q = [(charge.get(u, 0) + 1) % 3 - 1 for u in static["sites"][:6]]
    assert q == [0, -1, 0, 1, 0, -1]
    d = [q[(i + 1) % 6] - q[i - 1] for i in range(6)]
    assert d == [0, 0, 2, 0, -2, 0]
    paths, g, _ = BASE["read_records"](static, BASE["MOUNTS"])
    more, shifted_g, periods = BASE["read_records"](
        shifted, {"second": (2,), "fourth": (4,)}
    )
    paths.update(more)
    g.update(shifted_g)
    current = columns(paths, g, q)
    for mount, expected in (("near", (F(2), F(-1))), ("far", (F(12, 5), F(-12, 11)))):
        measured = [dot(current[mount], s) for s in SINES]
        reverse = [dot(s, [dot(row, d) for row in g[mount]]) for s in SINES]
        assert tuple(measured) == expected and measured == reverse
        print(mount, "signed circulation and reciprocal work readings:", measured)
    for mount, branch in (("one", 0), ("second", 2), ("fourth", 4)):
        BASE["check_inverse"](g[mount], (branch,))
        near = g["near"]
        expected = [
            value
            + current["near"][branch] * near[branch][s] / (3 - near[branch][branch])
            for s, value in enumerate(current["near"])
        ]
        assert current[mount] == expected
    assert [current[m][0] for m in ("near", "one", "second", "fourth")] == [
        0,
        0,
        F(3, 136),
        F(-3, 136),
    ]
    print(
        "New source cycles",
        periods,
        "two held circulation readings at source 0: +3/136 and -3/136.",
    )
    print(
        "Four-shot signed drive: same net transfers, change in bidirectional activity",
        circular_source(q),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
