"""Verify every signed payment. Score only the two exterior first receipts."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "device.py"))
AXES = D["AXES"]
THREE = AXES[:3]


def observe(cells, books, setting):
    """Only x,y readers' books are available. A mark with all three labels means minus."""
    signs = []
    for cell, bit in zip(cells, D["CHOICES"][AXES.index(setting)], strict=True):
        u, v = (str(cell[k]) for k in "xy"[:: 1 - 2 * bit])
        assert not books[v]
        (byte,) = bytes.fromhex(books[u])
        assert 3 <= byte % 8 <= 5 and byte // 8 in (3 + 2 * bit, 7)
        signs.append(-1 if byte // 8 == 7 else 1)
    return tuple(signs)


def replay(chart, cell, config, flip, side):
    """A disjoint pair. Recompute each door, payment and receiving slot."""
    units, masks, hands = {}, {}, {}
    codes = {k: bytearray() for k in cell}
    nearby = {cell[k]: k for k in cell}
    for k in cell:
        target, mask, amount = D["template"]().get(k, (None, 0, 0))
        units[k] = amount + int(k in D["SUPPLY"])
        masks[k] = mask
        hands[k] = chart[cell[k]][0].index(cell[target]) if target else 0

    def issue(u):
        assert units[u] > 1
        slot = hands[u]
        v = nearby[chart[cell[u]][0][slot]]
        incoming = chart[cell[v]][1].index(cell[u])
        msg = masks[u]
        codes[u].append(slot + 8 * msg)
        codes[v].append(incoming + 3 + 8 * msg)
        units[u] -= 1
        hands[u] = (slot + 1) % 3
        units[v] += 1
        masks[v] |= msg

    for phase in D["schedule"](config, flip):
        for u in phase:
            issue(u)
    for u in D["RETIRE"]:
        assert units[u] > 0
        units[u] -= 1
    for k in cell:
        assert units[k] == int(k not in ("x", "y", "eu", "g"))
        if k in ("x", "y"):
            assert not codes[k] and masks[k] == 0
        elif k not in ("u", "v"):
            assert masks[k] == 7
    assert masks["u"] == 3 + 4 * config[0] and masks["v"] == 5 + 2 * config[1 + flip]
    quiet = {k: bytes(w) for k, w in codes.items()}
    # Only one source per pair can pay at first. No cross-pair transfers.
    chosen, other = "uv"[:: 1 - 2 * side]
    units[chosen] += 2
    for u in (chosen, chosen, other, chosen):
        issue(u)
    assert max(units.values()) == 1 and masks["u"] == masks["v"] == 7
    return quiet, {str(cell[k]): w.hex() for k, w in codes.items()}


def variation(a, b):
    return (
        sum(abs(F(a[k], a.total()) - F(b[k], b.total())) for k in a.keys() | b.keys())
        / 2
    )


def audit(lab):
    cells, records = lab["cells"], lab["records"]
    chart = {int(u): v for u, v in lab["chart"].items()}
    assert len(cells) == 2 and len(chart) == 30
    assert set(chart) == {u for cell in cells for u in cell.values()}
    assert len(records) == 256
    rows = {}
    for name, axis, sign, ticket, flip in D["programs"]():
        config = D["source"](axis, sign, ticket)
        products = []
        for key, decisions in zip(AXES, D["CHOICES"], strict=True):
            books = records[name + key]
            two = observe(cells, books, key)
            products.append(two[0] * two[1])
            for j, (cell, s, side) in enumerate(
                zip(cells, config, decisions, strict=True)
            ):
                quiet, expected = replay(chart, cell, s, flip, side)
                assert all(books[u] == w for u, w in expected.items())
                if key == "Z":
                    if not flip:
                        if not j:
                            earlier = []
                        earlier.append(quiet)
                    else:
                        for k in ("eu", "e0", "e1", "cu", "c0", "c1", "u"):
                            assert quiet[k] == earlier[j][k]
        z, left, r, d = products
        assert sum(products) == 0 and z * left * r * d == 1
        # Pool all four *alternative* settings only to audit the source.
        zs = observe(cells, records[name + "Z"], "Z")
        ds = observe(cells, records[name + "D"], "D")
        assert observe(cells, records[name + "L"], "L") == (zs[0], ds[1])
        assert observe(cells, records[name + "R"], "R") == (ds[0], zs[1])
        values = zs[0], ds[0], zs[1], ds[1]
        if flip:
            old = rows[axis, sign, ticket, 0]
            assert old[0] == values[0] and old[2] == values[2]
            assert compare(old) == (z, r, left, d)
        rows[axis, sign, ticket, flip] = values
    return rows


def compare(s):
    a, x, b, y = s
    return (a * b, a * y, x * b, x * y)


def tree(s, first, side, next_minus, next_plus):
    """An adaptive exterior comparison. Retain both individual signs."""
    a = s[2 * first + side]
    b = s[2 * (1 - first) + (next_minus if a == -1 else next_plus)]
    return a, b


def certify(rows):
    pools = {}
    for i, t in product(THREE, range(2)):
        axis, flip = ("L", 1) if i == "R" else (i, 0)
        samples = pools[i, t] = [rows[axis, t, q, flip] for q in D["TICKETS"]]
        assert all(sum(col) == 0 for col in zip(*samples, strict=True))
        data = [compare(s) for s in samples]
        assert sorted(Counter(data).values()) == [2, 2, 4]
        totals = [sum(col) for col in zip(*data, strict=True)]
        assert totals == [
            (1 - 2 * t) * (8 if j == i else 0 if j == "D" else -4) for j in AXES
        ]
        if i == "Z":
            assert Counter(samples) == Counter(rows[i, t, q, 1] for q in D["TICKETS"])
    # Adaptive transcripts of the three pooled preparations. Also compare L+ to R+.
    distances = []
    for question in product(range(2), repeat=4):

        def counts(i, t):
            return Counter(tree(s, *question) for s in pools[i, t])

        a, b, c = [counts(i, 0) + counts(i, 1) for i in THREE]
        assert a == b == c == Counter({v: 4 for v in product((-1, 1), repeat=2)})
        distances.append(variation(counts("L", 0), counts("R", 0)))
    assert max(distances) == F(3, 4)
    hidden = [Counter(compare(s) for s in pools[i, 0] + pools[i, 1]) for i in THREE]
    assert {variation(a, b) for a, b in combinations(hidden, 2)} == {F(1, 4)}

    def witness(matrix):
        return sum(
            (2 if i == j else -3) * matrix[i][j] for i, j in product(range(3), repeat=2)
        )

    means = {
        (i, t): [F(sum(col), 8) for col in zip(*map(compare, pool), strict=True)]
        for (i, t), pool in pools.items()
    }
    value = witness(
        [
            [(a - b) / 2 for a, b in zip(means[i, 0], means[i, 1], strict=True)]
            for i in THREE
        ]
    )
    classical = max(
        witness([[a * b for b in r] for a in s])
        for s in product((-1, 1), repeat=3)
        for r in product((-1, 1), repeat=3)
    )
    assert (value, classical) == (15, 12)

    # Withhold the side=0 tickets. The neutral reference stays fair but one sign is biased.
    control = [rows["Z", 0, q, 0] for q in D["TICKETS"] if q[2]]
    assert all(sum(col) == 0 for col in zip(*control, strict=True))
    assert [sum(col) for col in zip(*map(compare, control), strict=True)] == [
        4,
        0,
        -4,
        0,
    ]
    return int(value), classical, max(distances)


def check():
    raw = decompress((HERE / "orders.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "c289445074f4aac11c5e18ad5af0a7e01b28a7563a3ee4abe65923a681d9299c"
    )
    labs = json.loads(raw)
    assert len(labs) == 3
    a, b, c = map(audit, labs)
    assert a == b == c
    return certify(a)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
