"""Independently reconstruct the incident and two outgoing bearings on paid books."""

from collections import Counter
from fractions import Fraction as Q
import gzip
import json
from math import sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
follow = run_path(str(HERE.parents[1] / "read.py"))["follow"]


def load(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def directions(science, port, fork):
    near, priority = (
        {int(s): v for s, v in science[k].items()} for k in ("near", "priority")
    )
    routes = []
    for hit in (False, True):
        row = science["trials"][f"1/{port if hit else 0}/0"]
        states, amb, *_ = follow(row, near, priority)
        assert len(states) == 1 and not amb
        route = states[0][1][row["donors"].index(2027)]
        assert route.count(fork) == 1
        i = route.index(fork)
        routes.append((route[: i + 1], route[i + 1]))
    (approach, solo), (other, hit) = routes
    assert approach == other and {approach[-2], hit, solo} == set(near[fork])
    return (approach[-2], hit, solo)


def survey(row, src, near, priority):
    funded = 0 if src is None else row["dose"]
    work = row["interior"]
    windows = row["trials"][str(src)]
    sides = {v for u in work for v in near[u]} - set(work)
    assert set(map(int, windows)) == set(work) | sides
    sent, received, counts = Counter(), Counter(), Counter()
    for u in map(int, windows):
        words = bytes.fromhex(windows[str(u)])
        credit = debit = 0
        stock = row["stock"][str(u)] + (funded if u == src else 0)
        start = row["hand"].get(str(u))
        for val in words:
            if val < 3:
                assert u in work and stock >= 2 and val == (start + debit) % 3
                sent[u, near[u][val]] += 1
                debit += 1
                stock -= 1
            else:
                assert 3 <= val < 6
                received[priority[u][val - 3], u] += 1
                credit += 1
                stock += 1
        counts[u] = debit
        if u in work:
            assert stock == row["stock"][str(u)] == 1 and debit % 3 == 0
        else:
            assert not debit
    assert (
        sent == received
        and sum(n for (_, v), n in sent.items() if v in sides) == funded
    )
    if not funded:
        assert not sent
    return counts


def matrix(science, data, port, fork, extended, hit, legs):
    near, priority = (
        {int(s): v for s, v in data[k].items()} for k in ("near", "priority")
    )
    shot = science["trials"][f"1/{port if hit else 0}/0"]
    ref = shot["pages"]
    traps = {p["trap"] for p in science["guide"]["ports"].values()}
    row = data["records"][f"{port}/{extended}/{hit}"]
    interior = row["interior"]
    assert interior[:4] == [fork, *near[fork]]
    assert len(interior) == 4 + extended
    if extended:
        assert set(near[interior[-1]]) & set(interior) == {legs[1]}
    assert row["dose"] == (141 if extended else 18)
    for u, word in row["prefix"].items():
        assert word == ref.get(u, "")
        words = bytes.fromhex(word)
        debit = sum(v < 3 for v in words)
        assert (
            row["stock"][u]
            == int(int(u) not in traps)
            + shot["donors"].count(int(u))
            + len(words)
            - 2 * debit
        )
        if u in science["near"]:
            assert near[int(u)] == science["near"][u]
            assert priority[int(u)] == science["priority"][u]
    blank = survey(row, None, near, priority)
    donors = interior[:4]
    assert set(row["trials"]) == {"None", *map(str, donors)}
    columns = {u: survey(row, u, near, priority) for u in donors}
    h = {
        (i, j): Q(columns[j][i] - blank[i], 3 * row["dose"])
        for j in donors
        for i in donors
    }
    assert all(h[i, j] == h[j, i] for i in donors for j in donors)
    assert all(
        len(set(near[u])) == 3 and all(u in near[v] for v in near[u]) for u in donors
    )
    assert all(not (set(near[v]) & set(donors[1:])) for v in donors[1:])
    # Restored complete three-door turns provide the columns of the grounded inverse.
    for j in donors:
        turns = {u: Q(columns[j][u], 3 * row["dose"]) for u in interior}
        for u in interior:
            assert 3 * turns[u] - sum(turns.get(v, 0) for v in near[u]) == int(u == j)

    # Each paid distance D is squared. Polarization produces Gram for outward legs.
    def dist(i, j):
        return h[i, i] + h[j, j] - h[i, j] - h[j, i]

    return [
        [(dist(i, fork) + dist(j, fork) - dist(i, j)) / 2 for j in legs] for i in legs
    ]


def main():
    data = load(HERE / "books.json.gz")
    science = load(HERE.parent / "books.json.gz")
    assert set(data["records"]) == {
        f"{p}/{e}/{h}" for p in (2, 4) for e in (0, 1) for h in (0, 1)
    }
    for port, fork in ((2, 1896), (4, 1960)):
        legs = directions(science, port, fork)
        for extended in (0, 1):
            a = matrix(science, data, port, fork, extended, 0, legs)
            assert a == matrix(science, data, port, fork, extended, 1, legs)
            rows = (
                [[79, 30, 32], [30, 81, 30], [32, 30, 79]]
                if extended
                else [[5, 2, 2], [2, 5, 2], [2, 2, 5]]
            )
            assert a == [[Q(x, 141 if extended else 9) for x in row] for row in rows]
            # All three leading principal minors are positive on this measured aperture.
            x, y, z = a[0]
            _, v, w = a[1]
            _, _, t = a[2]
            assert (
                x > 0
                and x * v - y * y > 0
                and x * v * t + 2 * y * z * w - x * w * w - v * z * z - t * y * y > 0
            )
            c2 = w * w / (v * t)
            assert w > 0 and c2 == (Q(100, 711) if extended else Q(4, 25))
            c = sqrt(c2)
            print(
                f"Fork {fork}, {4 + extended} stations, legs {legs}: exit cosine {c:.8f}; "
                f"change/mean positive magnitude >= {sqrt(2 * (1 - c)):.8f}."
            )
            assert (
                y > 0 and y * y / (x * v) == c2
            )  # incoming travel reverses the first outward bearing


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
