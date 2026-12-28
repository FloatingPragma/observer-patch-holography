"""Read the bilateral pulse books, score the two remote witnesses and test the Green response."""

from collections import Counter
from fractions import Fraction as F
import gzip
from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
OPENINGS = list(product(range(3), repeat=6))


def decode(books, target, launch, opening, doors, slots):
    """Follow the sole unmarked moving surplus by its synchronized local tickets."""
    words = [bytes.fromhex(b) for b in books]
    cursor = [0] * 12
    hands = list(opening)
    u = launch
    path = [u]
    while u < 6 and u != target:
        side = words[u][cursor[u]]
        cursor[u] += 1
        assert side == hands[u]
        hands[u] = (side + 1) % 3
        v = doors[u][side]
        receipt = words[v][cursor[v]]
        cursor[v] += 1
        assert receipt in (3, 4, 5) and slots[v][receipt - 3] == u
        path.append(v)
        u = v
    assert all(len(w) == c for w, c in zip(words, cursor, strict=True))
    return path


def rooted(opening, doors, target):
    """All last-used arrows on active ring stations lead to a catcher or the target."""
    for start in range(6):
        u = start
        visited = set()
        while u < 6 and u != target:
            if u in visited:
                return False
            visited.add(u)
            u = doors[u][(opening[u] - 1) % 3]
    return True


def tally(paths, selected):
    counts = Counter(
        path[-1] for keep, path in zip(selected, paths, strict=True) if keep
    )
    n = counts.total()
    return n, [F(counts[6 + i], n) for i in range(6)]


def rotate(site, steps):
    return (site // 6) * 6 + (site + steps) % 6


def rotated_opening(opening, steps, doors):
    result = [0] * 6
    for u, side in enumerate(opening):
        v = rotate(u, steps)
        result[v] = doors[v].index(rotate(doors[u][side], steps))
    return tuple(result)


def check_sign_controls(histories, doors):
    # Carry each ready exit with the apparatus and match whole flights, including repeat visits.
    for steps in (1, 2):
        for side in range(3):
            current = rotated_opening((side,) * 6, steps, doors)
            following = rotated_opening(((side + 1) % 3,) * 6, steps, doors)
            assert all(
                (a + 1) % 3 == b for a, b in zip(current, following, strict=True)
            )
        for p in (0, 3):
            compared = dict(zip(OPENINGS, histories[1 + steps, p + steps], strict=True))
            for opening, path in zip(OPENINGS, histories[1, p], strict=True):
                assert [rotate(u, steps) for u in path] == compared[
                    rotated_opening(opening, steps, doors)
                ]


def main():
    with gzip.open(HERE / "books.json.gz") as stream:
        data = json.load(stream)
    with gzip.open(HERE / "signs.json.gz") as stream:
        controls = json.load(stream)
    for key in ("charts", "ring", "rim", "dark"):
        assert data[key] == controls[key]
    assert data["dark"] == []
    sites = data["ring"] + data["rim"]
    index = {u: i for i, u in enumerate(sites)}
    doors, slots = [], []
    for u in sites:
        out, incoming = data["charts"][str(u)]
        doors.append([index.get(v) for v in out])
        slots.append([index.get(v) for v in incoming])
    for i in range(6):
        assert set(doors[i]) == {(i - 1) % 6, (i + 1) % 6, 6 + i}
    all_open = [True] * len(OPENINGS)
    forest = {t: [rooted(h, doors, t) for h in OPENINGS] for t in (-1, 1, 2, 3, 5)}
    responses, histories = {}, {}
    for key, cases in (data["cases"] | controls["cases"]).items():
        t, p = map(int, key.split("/"))
        paths = [
            decode(words, t, p, h, doors, slots)
            for h, words in zip(OPENINGS, cases, strict=True)
        ]
        histories[t, p] = paths
        balanced = Counter()
        for keep, path in zip(forest[t], paths, strict=True):
            if keep:
                balanced.update(zip(path, path[1:]))
        for i in range(6):
            assert len({balanced[i, v] for v in doors[i]}) == 1
        for name, selected in (
            ("all", all_open),
            ("common", forest[-1]),
            ("adapted", forest[t]),
        ):
            responses[name, t, p] = tally(paths, selected)
    assert sum(map(len, histories.values())) == 10206
    check_sign_controls(histories, doors)
    for (t, p), paths in histories.items():
        if t >= 0:
            for old, new in zip(histories[-1, p], paths, strict=True):
                expect = old[: old.index(t) + 1] if t in old else old
                assert expect == new

    # Infer the whole intact response from counted arrivals. Verify its equation
    # on the measured contact graph, independently of every hidden-target result.
    green = [responses["common", -1, p][1] for p in range(6)]
    assert all(responses["common", -1, p][0] == 320 for p in range(6))
    for i, row in enumerate(green):
        for j, value in enumerate(row):
            assert 3 * value - row[(j + 1) % 6] - row[j - 1] == int(i == j)
            assert green[j][i] == value
    print(
        "Intact, 320-enrollment counts from station 0:",
        [int(320 * v) for v in green[0]],
    )
    for t, p in sorted(histories):
        if t < 0:
            continue
        forecast = [
            green[p][j] - green[p][t] * green[t][j] / green[t][t] for j in range(6)
        ]
        assert forecast == responses["adapted", t, p][1]
        assert forecast != responses["all", t, p][1]
        assert forecast != responses["common", t, p][1]
        for name in ("all", "common", "adapted"):
            n, rates = responses[name, t, p]
            assert sum(rates) < 1
            # The two protected remote counters rotate with the sign control.
            shift = 0 if t == 5 else t - 1
            j, k = (2 + shift) % 6, (4 + shift) % 6
            print(
                t, p, name, n, int(n * rates[j]), int(n * rates[k]), rates == forecast
            )

    counts = []
    for t in (1, 5):
        n, rates = responses["all", t, 0]
        counts.append((int(n * rates[2]), int(n * rates[4])))
    assert counts == [(3, 27), (36, 3)]
    assert F(counts[0][1] + counts[1][0], sum(a + b for a, b in counts)) == F(21, 23)


if __name__ == "__main__":
    main()
