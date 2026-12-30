"""Read the five receivers' native entries and the independent post-signal sales."""

from fractions import Fraction
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PULSE = run_path(str(HERE.parents[1] / "read.py"))
POINTS = tuple((x, -3) for x in (1, 4, 7, 10, 13))
BUYERS = (64157, 62751, 62737, 63159, 63161)
ARMS = {"blank", "left", "right", "both", "swapped"}


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def check_pairs(doors, books):
    assert set(doors) == set(books)
    for uid in BUYERS:
        u = str(uid)
        word = bytes.fromhex(books[u])
        for door, vid in enumerate(doors[u]):
            v = str(vid)
            nbr = bytes.fromhex(books[v])
            for x, sx, y, sy in (
                (word, door, nbr, 3 + sorted(doors[v]).index(uid)),
                (nbr, doors[v].index(uid), word, 3 + sorted(doors[u]).index(vid)),
            ):
                assert [w // 8 for w in x if w % 8 == sx] == [
                    w // 8 for w in y if w % 8 == sy
                ]


def decode(panel, u):
    _, _, offsets = PULSE["RIG"]["LAB"]["chart"](202, 0)
    raw = bytes.fromhex(panel[str(u)])
    assert all(k < 6 for k in raw)
    return list(PULSE["READ"]["decode"](u // 2, offsets[u // 2], False, raw.hex()))


def science(raw, variant):
    assert tuple(raw["buyers"]) == BUYERS and tuple(map(tuple, raw["points"])) == POINTS
    assert set(raw["science"]) == ARMS
    disc, xy, _ = PULSE["RIG"]["LAB"]["chart"](202, 0)
    assert all(
        disc.sparse(u // 2) == u and xy[u // 2] == p for u, p in zip(BUYERS, POINTS)
    )
    reference = load(HERE.parents[1] / "wider.json.gz")["202/44/0/0"]
    shifted = {
        "left": [[63214, 63213], [63213, 63224]],
        "right": [[63156, 63203], [63203, 63224]],
    }
    arms = {
        "both": ["left", "right"],
        "swapped": ["right", "left"],
        "left": ["left"],
        "right": ["right"],
        "blank": [],
    }
    readings = {}
    for setting, run in raw["science"].items():
        books = run["books"]
        dark = raw["science"]["blank"]["books"]
        for u, encoded in books.items():
            words = bytes.fromhex(encoded)
            blank = bytes.fromhex(dark[u])
            assert max(words, default=0) < 6 and max(blank, default=0) < 6
            assert all(words.count(op) == blank.count(op) for op in range(6))
        if variant == "local":
            assert [list(map(int, event[:2])) for event in run["paid"]] == [
                pair for side in arms[setting] for pair in shifted[side]
            ]
        else:
            assert reference[setting]["early"] == run["paid"]
        if variant == "science":
            for u in set(books) & reference[setting]["books"].keys():
                assert books[u] == reference[setting]["books"][u]
        check_pairs(raw["doors"], books)
        readings[setting] = []
        for j, u in enumerate(BUYERS):
            word = decode(books, u)
            limit = 3 + 2 * j
            groups = [g for g in PULSE["READ"]["groups"](word) if "2" in g][:limit]
            assert len(groups) == limit and all(g.count("2") == 1 for g in groups)
            prefix = PULSE["readings"](word)[:limit]
            if variant == "local":
                if j == 4:
                    assert prefix[:3] == (
                        [0, 1, -1] if len(arms[setting]) == 2 else [0] * 3
                    )
            else:
                present = len(arms[setting]) == 2 and (j < 4 or variant == "wider")
                assert prefix == [0] * (limit - 2) + ([1, -1] if present else [0, 0])
            readings[setting].append(prefix)
    assert raw["science"]["both"]["books"] == raw["science"]["swapped"]["books"]
    if variant == "science":
        dark = raw["science"]["blank"]["books"]["63161"]
        assert (
            len(dark) == 2 * 1262 and raw["science"]["both"]["books"]["63161"] == dark
        )
    return readings


def principal_pivots(gram):
    rows = [list(map(Fraction, row)) for row in gram]
    diagonals = []
    for k in range(len(rows)):
        pivot = rows[k][k]
        diagonals.append(pivot)
        assert pivot != 0
        for i in range(k + 1, len(rows)):
            ratio = rows[i][k] / pivot
            for j in range(k + 1, len(rows)):
                rows[i][j] -= ratio * rows[k][j]
    return diagonals


def minimum_distance_correction(gram):
    """Smaller changes to every squared distance keep this Gram matrix invertible."""
    n = len(gram)
    rows = [
        list(row) + [Fraction(i == j) for j in range(n)] for i, row in enumerate(gram)
    ]
    for k in range(n):
        pivot = rows[k][k]
        rows[k] = [x / pivot for x in rows[k]]
        for i, row in enumerate(rows):
            if i != k:
                rows[i] = [x - row[k] * y for x, y in zip(row, rows[k])]
    inverse_norm = max(sum(map(abs, row[n:])) for row in rows)
    # A diagonal changes by at most e; an off-diagonal by at most 3e/2.
    return 1 / (inverse_norm * (1 + Fraction(3, 2) * (n - 1)))


def prices(raw, reference):
    assert tuple(raw["buyers"]) == BUYERS and raw["doors"] == reference["doors"]
    assert raw["paid"] == reference["science"]["both"]["paid"]
    before = raw["before"]
    check_pairs(raw["doors"], before)
    for j, u in enumerate(BUYERS):
        old = decode(reference["science"]["both"]["books"], u)
        new = decode(before, u)
        stop = PULSE["closed_prefix"](old, 3 + 2 * j)
        assert old[:stop] == new[:stop]
    assert set(raw["sales"]) == {f"{u}/{n}" for n in (96, 192) for u in BUYERS}
    out = {}
    for n in (96, 192):
        issues = []
        for u in BUYERS:
            tails = raw["sales"][f"{u}/{n}"]
            check_pairs(raw["doors"], tails)
            issues.append(
                [sum(w % 8 < 3 for w in bytes.fromhex(tails[str(v)])) for v in BUYERS]
            )
        d = [
            [
                issues[i][i] + issues[j][j] - issues[i][j] - issues[j][i]
                for j in range(5)
            ]
            for i in range(5)
        ]
        gram = [
            [Fraction(d[0][i] + d[0][j] - d[i][j], 6 * n) for j in range(1, 5)]
            for i in range(1, 5)
        ]
        pivots = principal_pivots(gram)
        assert all(x > 0 for x in pivots)
        out[n] = (d, pivots, minimum_distance_correction(gram))
    return out


if __name__ == "__main__":
    assert __debug__
    for variant in ("science", "wider", "local"):
        original = load(HERE / f"{variant}.json.gz")
        results = science(original, variant)
        if variant == "local":
            print("Local source, fifth counter", results["both"][-1][:3])
            continue
        print(
            variant, "joint source, receiver pairs", [v[-2:] for v in results["both"]]
        )
        sale = "work" if variant == "science" else "wide_work"
        costs = prices(load(HERE / f"{sale}.json.gz"), original)
        for dose, (matrix, pivots, lower) in costs.items():
            print(
                dose,
                matrix,
                "Gram pivots",
                [str(x) for x in pivots],
                "squared-distance correction at least",
                str(lower),
                float(lower),
            )
        a, b = costs[96][0], costs[192][0]
        delta = max(
            abs(Fraction(a[i][j], 288) - Fraction(b[i][j], 576))
            for i in range(5)
            for j in range(i)
        )
        print("Largest dose change in a measured squared price", delta)
