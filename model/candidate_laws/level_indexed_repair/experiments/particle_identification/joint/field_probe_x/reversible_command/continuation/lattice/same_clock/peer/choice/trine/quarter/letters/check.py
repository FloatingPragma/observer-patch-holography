"""Read only J for the forecasts. Check routes, bills and sealed controls separately."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import combinations, pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "read.py"))
MATCH = run_path(str(HERE.parent / "after" / "request" / "check.py"))["match"]
DIGEST = "4708e102c7bd6b405f6213fea8610e80d49edb96f70ff03c5d4ff12857fca7b2"


def predict(word, port):
    """Only J's original Z and its next five incoming doors are needed."""
    z = R["observe"](word[:4])
    incoming = [port[x % 8 - 3] for x in word if x % 8 >= 3]
    first = incoming[3:6]
    last = incoming[6:8]
    assert sorted(first) == [0, 1, 2] and sorted(last) == [0, 2]
    a = first.index(0) < first.index(2)
    b = first.index(1) < first.index(2)
    c = last[0] == 2
    mask = int(a) + 2 * int(b) + 4 * int(c)
    return (
        tuple(z * (-1) ** ((mask & s).bit_count()) for s in range(8)),
        a != b,
        (mask, z),
    )


def laplacian(column):
    """Build an affine density on the hyperplane perpendicular to all ones."""
    p = [F(column[v, z], column.total()) for v in (1, 2, 5, 6, 7) for z in (1, -1)]
    matrix = [[F(0)] * 10 for _ in range(10)]

    def edge(i, j, w):
        assert w >= 0
        matrix[i][i] += w
        matrix[j][j] += w
        matrix[i][j] -= w
        matrix[j][i] -= w

    for i in range(8):
        j = 7 - i
        w = (p[i] + p[j]) / 3 - (4 * (p[8] + p[9]) - 1) / 24
        if i < j:
            edge(i, j, w)
        edge(i, 8 + i % 2, p[i] - w)
    assert [row[i] for i, row in enumerate(matrix)] == p
    assert not any(map(sum, matrix))
    return matrix


def advantage(poles, pools):
    for law in poles.values():
        laplacian(law)
    first, second = map(laplacian, pools[:2])
    a = first[2][2] - second[2][2]
    b = first[2][8] - second[2][8]
    c = first[8][8] - second[8][8]
    assert (a, b, c) == (0, F(-1, 16), F(1, 8))
    # Projecting onto two rotated coordinates before compression.
    u, v = (9 * a + 6 * b + c) / 10, (a - 6 * b + 9 * c) / 10
    assert (u, v) == (F(-1, 40), F(3, 20))
    assert F(5, 8) + (abs(u) + abs(v) - abs(a) - abs(c)) / 4 == F(51, 80)


def shorter(short, archive, lab, port, chart, start):
    j = archive["root"]
    assert short["mount"] == archive["mount"]
    assert set(short["records"]) == set("01234567")
    expect = {
        "four": "ABCA BCAA ACAB CABA ABAC BACA AACB ACBA".split(),
        "three": "ABC BAC ABC ABC ABC BCA ACB CAB".split(),
    }
    for s, row in short["records"].items():
        old = {
            int(u): bytes.fromhex(w)
            for u, w in archive["records"][row["tag"] + "0"].items()
        }
        split = 0
        for i, c in enumerate(archive["cells"]):
            x, y = [b // 8 for b in old[c["v"]] if b % 8 >= 3]
            split += int((x == 7) != (y == 7)) << i
        assert split == int(s)
        for kind, table in expect.items():
            words = {int(u): bytes.fromhex(w) for u, w in row[kind].items()}
            assert all(words.get(u, b"").startswith(w) for u, w in old.items())
            MATCH(words, chart, start)
            gates = ["ABC".index(label) for label in table[split]]
            assert all(x // 8 == 7 and x % 8 >= 3 for x in words[j][5 : 5 + len(gates)])
            assert [port[x % 8 - 3] for x in words[j][5 : 5 + len(gates)]] == gates
            bill = active_sequence(words, old, lab["paths"], chart, gates)
            assert bill == {int(k): n for k, n in short["bills"][kind].items()}
            assert sum(bill.values()) == {"four": 40, "three": 21}[kind]


def ten_cells(data, turn):
    """Audit sufficiency, the binary decisions and the tie argument."""
    # Orient the input axes to give the named output sharp poles.
    axes = (0, 7, 4, 1, 2) if turn else (0, 1, 2, 4, 7)
    signs = (-1, 1)
    cells = {(v, z) for v in (1, 2, 5, 6, 7) for z in signs}
    poles = {}
    pools = []
    for axis in (*axes, "T"):
        pool = Counter()
        for s in signs:
            keys = [f"{v}{x}{turn}" for v, x in R["Q"]["enroll"](axis, s < 0)]
            column = Counter(data[k][3] for k in keys)
            assert set(column) <= cells
            if axis in axes:
                axis_out = (0, 1, 2, 4, 7)[axes.index(axis)]
                assert all(
                    z * (-1) ** ((axis_out & v).bit_count()) == s for (v, z) in column
                )
            # From a reported cell, reconstruct every instruction multiplicity
            # by drawing the four orientations with equal weights.
            restored = Counter()
            for cell, n in column.items():
                block = [k for k, row in data.items() if row[3] == cell]
                assert n % 4 == 0 and len(block) == 4
                restored.update({k: n // 4 for k in block})
            assert restored == Counter(keys)
            poles[axis, s] = column
            pool += column
        pools.append(pool)
    advantage(poles, pools)
    for i, j in combinations(range(6), 2):
        # Put T on the same denominator for the one-shot comparison.
        p, q = [
            Counter({k: 128 * n // c.total() for k, n in c.items()})
            for c in (pools[i], pools[j])
        ]
        want = (
            (84 if i == 0 else 76)
            if j == 5
            else (80 if i == 0 or (i, j) in ((1, 2), (3, 4)) else 72)
        )
        assert (p | q).total() == 2 * want
    for v, z in cells:
        row = [p[v, z] for p in pools[:5]]
        assert (
            row
            == {
                1: [4, 8, 4, 4, 8],
                2: [4, 4, 8, 4, 8],
                5: [4, 8, 4, 8, 4],
                6: [4, 4, 8, 8, 4],
                7: [16, 8, 8, 8, 8],
            }[v]
        )
    for i, j in combinations(sorted(cells), 2):
        # If no common sign of a preparation sees both, its cross block is zero.
        zero = {
            a
            for a, axis in enumerate(axes)
            if not any(poles[axis, s][i] * poles[axis, s][j] for s in signs)
        }
        assert zero
        for _ in range(5):
            zero |= {
                b
                for a in zero
                for b in range(5)
                if any(pools[a][c] == pools[b][c] for c in (i, j))
            }
        assert len(zero) == 5


def panel(data, turn):
    pools = []
    for axis in (0, 1 if turn else 4):
        pool = [
            f"{v}{x}{turn}"
            for minus in (False, True)
            for v, x in R["Q"]["enroll"](axis, minus)
        ]
        assert len(pool) == 64
        pools.append(pool)

    # Best equal prior count for keys, h alone, the active and the control books.
    def optimum(f):
        hist = [Counter(f(k) for k in pool) for pool in pools]
        return (hist[0] | hist[1]).total()

    assert optimum(lambda k: k) == 80
    assert [sum(data[k][0] for k in pool) for pool in pools] == [32, 48]
    assert [optimum(lambda k: data[k][i]) for i in range(3)] == [80, 80, 64]


def active_sequence(words, old, routes, chart, gates):
    """Check every funded hop against its local book, including all detours."""
    cursor = Counter({u: len(w) for u, w in old.items()})
    bill = Counter()

    def next_byte(u):
        x = words[u][cursor[u]]
        cursor[u] += 1
        return x

    for arm in gates:
        for step, (u, v) in enumerate(pairwise(routes[arm])):
            for turn in range(3):
                out = next_byte(u)
                assert out % 8 < 3
                end = chart[u][0][out % 8]
                assert next_byte(end) == 8 * (out // 8) + 3 + chart[end][1].index(u)
                if end == v:
                    break
            else:
                raise AssertionError("Missing directed payment")
            bill[u] += turn + int(not step)
    return dict(bill)


def check(archive, lab, short, answers):
    assert lab["mount"] == archive["mount"]
    j = archive["root"]
    chart = {int(k): v for k, v in lab["chart"].items()}
    assert all(chart[int(k)] == v for k, v in archive["chart"].items())
    paths = lab["paths"]
    for path, cell in zip(paths, archive["cells"], strict=True):
        assert path[:2] == [cell["v"], cell["y"]] and path[-1] == j
        assert all(archive["parent"][str(u)] == v for u, v in pairwise(path[1:]))
    arms = [path[-2] for path in paths]
    port = [arms.index(h) for h in chart[j][1]]
    start = {
        c[k]: m
        for c in archive["cells"]
        for k, (_, m, _) in R["D"]["template"]().items()
    }
    grants = {int(k): n for k, n in lab["grants"].items()}
    shorter(short, archive, lab, port, chart, start)
    assert sum(grants.values()) == 67
    counts = None
    data = {}
    failed = 0
    assert set(lab["rows"]) == {tag for tag, _, _ in R["Q"]["programs"]()}
    for tag, row in lab["rows"].items():
        expected = answers[tuple(map(int, tag))]
        old = {
            int(u): bytes.fromhex(w) for u, w in archive["records"][tag + "0"].items()
        }
        split = []
        for c in archive["cells"]:
            x, y = [b // 8 for b in old[c["v"]] if b % 8 >= 3]
            split.append((x == 7) != (y == 7))
        books = {}
        for kind in ("tell", "late"):
            words = {int(u): bytes.fromhex(w) for u, w in row[kind].items()}
            assert all(words.get(u, b"").startswith(w) for u, w in old.items())
            MATCH(words, chart, start)
            # Same total issues and receipts at every station after settlement.
            volume = {u: (sum(x % 8 < 3 for x in w), len(w)) for u, w in words.items()}
            if counts is None:
                counts = volume
            assert counts == volume
            a, b, c = split if kind == "tell" else (False, False, False)
            gates = sorted((0, 1, 2), key=lambda i: not (a, b, True)[i]) + (
                [2, 0] if c else [0, 2]
            )
            assert active_sequence(words, old, paths, chart, gates) == grants
            assert all(x // 8 == 7 and x % 8 >= 3 for x in words[j][5:10])
            books[kind] = words[j]
            predicted, h, cell = predict(words[j], port)
            if kind == "tell":
                assert predicted == expected and h == (a != b)
                parity = h
                reported = cell
            else:
                assert not h and len(set(predicted)) == 1
                failed += sum(p != q for p, q in zip(predicted, expected, strict=True))
        data[tag] = parity, books["tell"], books["late"], reported
    for turn in (0, 1):
        panel(data, turn)
        ten_cells({k: r for k, r in data.items() if int(k[-1]) == turn}, turn)
    assert failed == 448
    print(lab["mount"], sum(grants.values()), counts[j], len(data) * 7, failed)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    answers = R["check"]()
    original = json.loads(decompress((HERE.parent / "books.json.gz").read_bytes()))
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    transfer = decompress((HERE / "short.json.gz").read_bytes())
    assert (
        sha256(transfer).hexdigest()
        == "a1c0bca6e1698301d2d35a8fcd51bba716c052a6c08dacbc6edf2e1df77a546a"
    )
    for archive, lab, short in zip(
        original, json.loads(raw), json.loads(transfer), strict=True
    ):
        check(archive, lab, short, answers)
