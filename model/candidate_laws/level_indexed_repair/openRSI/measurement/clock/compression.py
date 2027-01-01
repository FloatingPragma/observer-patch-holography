"""Read J's messages. Check the nine-dimensional bound and its sharp construction."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from math import prod
from pathlib import Path
from runpy import run_path

D = run_path(str(Path(__file__).with_name("disclosure.py")))
DIGEST = "4708e102c7bd6b405f6213fea8610e80d49edb96f70ff03c5d4ff12857fca7b2"
CELLS = tuple(product((1, 2, 5, 6, 7), (1, -1)))
J = range(10)
RELATIONS = (
    (1, -1, 1, -1, 1, -1, 0, 0, 0, 0),
    (0, 0, 1, 0, 1, 0, -1, 0, -1, 0),
    (0, 0, 0, 1, 0, 1, 0, -1, 0, -1),
)


def read(base, lab):
    assert base["mount"] == lab["mount"]
    j = str(base["root"])
    assert j == ("1028" if base["mount"][0] == 4 else "32674306")
    arms = [path[-2] for path in lab["paths"]]
    incoming = [arms.index(u) for u in lab["chart"][j][1]]
    result = {}
    for tag, row in lab["rows"].items():
        word = row["tell"][j]
        assert word.startswith(base["records"][tag + "0"][j])
        z = prod(D["signs"](word)[:3])
        doors = [incoming[x % 8 - 3] for x in bytes.fromhex(word) if x % 8 >= 3]
        first, last = doors[3:6], doors[6:8]
        assert sorted(first) == [0, 1, 2] and sorted(last) == [0, 2]
        v = sum(1 << i for i in (0, 1) if first.index(i) < first.index(2))
        v += 4 * (last[0] == 2)
        for s in range(8):
            actual = prod(D["signs"](base["records"][tag + str(s)][j]))
            assert z * (-1) ** ((s & v).bit_count()) == actual
        result[tag] = v, z
    assert len(result) == 128
    return result


def table(data, device, turn):
    axes = (0, 7, 4, 1, 2) if turn else (0, 1, 2, 4, 7)
    rows = []
    for axis, minus in product((*axes, "T"), (False, True)):
        keys = Counter(f"{v}{x}{turn}" for v, x in device["enroll"](axis, minus))
        counts = Counter(data[k] for k in keys.elements())
        assert set(counts) <= set(CELLS)
        restored = Counter()
        for cell, n in counts.items():
            tags = [k for k, c in data.items() if k[-1] == str(turn) and c == cell]
            assert len(tags) == 4 and n % 4 == 0
            restored.update({k: n // 4 for k in tags})
        assert keys == restored
        scale = keys.total() // 16
        row = [counts[c] // scale for c in CELLS]
        assert sum(row) == 16
        rows.append(row)
    return rows


def rank(rows):
    basis = {}
    for row in rows:
        v = list(map(Fraction, row))
        for pivot, b in basis.items():
            v = [x - v[pivot] * y for x, y in zip(v, b, strict=True)]
        if any(v):
            p = next(i for i, x in enumerate(v) if x)
            basis[p] = [x / v[p] for x in v]
    return len(basis)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def hub(i):
    return 8 + i % 2


def structure(rows):
    sharp = rows[:10]
    assert rank(sharp) == 7 and rank(RELATIONS) == 3
    assert all(dot(r, c) == 0 for r in RELATIONS for c in zip(*sharp))
    for i, j in combinations(J, 2):
        both = [k for k in J if sharp[k][i] and sharp[k][j]]
        minor = [[r[k] for k in both] for r in RELATIONS]
        survives = i < 8 and j in (7 - i, hub(i))
        assert len(both) - rank(minor) == int(survives)
        if survives:
            assert all(sum(row) == 0 for row in minor)

    for sign in (0, 1):
        assert sharp[sign] == [0 if i % 2 != sign else (2 if i < 8 else 8) for i in J]
    for i in range(8):
        h, j = hub(i), 7 - i
        assert sharp[i % 2][i] == 2 and sharp[i % 2][h] == 8
        # Leaf equation, then a pole omitting both leaves with the other hub.
        assert any(r[i] == 2 and r[j] == 4 and not r[h] for r in sharp[2:])
        assert any(r[17 - h] and not (r[i] or r[j]) for r in sharp[2:6])
    assert all((r[8], r[9]) in ((4, 0), (0, 4)) for r in sharp[2:])
    for h in (8, 9):
        pairs = set()
        for r in sharp[2:]:
            if r[h]:
                assert r[h] == 4 and not r[17 - h]
                pair = tuple(i for i in range(8) if r[i] == 4)
                assert len(pair) == 2 and all(hub(i) == h for i in pair)
                assert all(r[7 - i] == 2 for i in pair) and sum(r) == 16
                pairs.add(tuple(i - h + 8 for i in pair))
        assert pairs == {(0, 2), (0, 4), (2, 6), (4, 6)}


def attain(rows, turn):
    """Apply the congruence scaling active peripheral coordinates by sqrt(2)."""
    active = {2, 3, 4, 5} if turn else {0, 1, 6, 7}
    live = active | {8, 9}
    matrices = []
    for k, row in enumerate(rows):
        m = [[0] * 10 for _ in J]

        def edge(i, j, weight):
            m[i][j] = m[j][i] = -weight

        for i in J:
            m[i][i] = row[i] * (2 if i in active else 1)
        if k < 10:
            for i in active:
                if row[i] and row[hub(i)]:
                    edge(i, hub(i), 4)
                if row[i] and row[7 - i]:
                    edge(i, 7 - i, 4)
        else:
            i = (4 if turn else 0) + k % 2
            edge(i, hub(i), 2)
            edge(i, 7 - i, 2)
            edge(8, 9, 1)
        # A graph Laplacian on live coordinates plus isolated positive diagonals.
        for i in J:
            assert all(m[i][j] <= 0 for j in J if j != i)
            assert sum(m[i]) == (0 if i in live else row[i])
        matrices.append(m)
    # Invertible congruence preserves dimension and all mixture relations.
    assert rank(rows) == rank([[x for r in m for x in r] for m in matrices]) == 8
    assert rank([r for m in matrices for r in m]) == 9

    for k in range(2, 10, 2):
        delta = [
            [
                sum(
                    s * matrices[p][i][j]
                    for p, s in ((0, 1), (1, 1), (k, -1), (k + 1, -1))
                )
                for j in J
            ]
            for i in J
        ]
        # Undo the congruence on the diagonal for the observed guessing limit.
        assert sum(abs(delta[i][i]) // (2 if i in active else 1) for i in J) == 16
        used = set()
        for h in (8, 9):
            (a,) = [i for i in active if delta[h][i]]
            block = [h, a, 7 - a]
            used.update(block)
            assert [[delta[i][j] for j in block] for i in block] == [
                [4, -4, 0],
                [-4, 0, 4],
                [0, 4, -4],
            ]
            assert not any(delta[i][j] for i in block for j in J if j not in block)
        assert used == live
        assert all(
            delta[i][j] == 0 or (i == j and delta[i][i] < 0)
            for i in J
            if i not in live
            for j in J
        )


def main():
    source = D["SOURCE"]
    assert sha256((source / "device.py").read_bytes()).hexdigest() == D["DEVICE_DIGEST"]
    device = run_path(str(source / "device.py"))
    bases = D["archive"](source, D["SOURCE_DIGEST"])
    reports = D["archive"](source / "letters", DIGEST)
    assert [b["mount"] for b in bases] == [[4, 1], [5, 1], [6, -1]]
    for base, lab in zip(bases, reports, strict=True):
        data = read(base, lab)
        for turn in (0, 1):
            rows = table(data, device, turn)
            structure(rows)
            attain(rows, turn)
        print(base["mount"], "Both orders. Twelve preparations. Rank nine attained.")
    print("Sharp Z comparison. Two active triples and no extra positive eigenvalue.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
