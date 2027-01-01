"""On known supports four or five settings suffice with D's writers open."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path

LAW = Path(__file__).resolve().parents[3]
FOUR = (
    LAW
    / "experiments/particle_identification/joint/field_probe_x/reversible_command"
    / "continuation/lattice/same_clock/peer/choice/trine/quarter/four"
)
READ = run_path(str(FOUR / "read.py"))
D = READ["D"]
Q = D["Q"]
PAD = tuple(product(range(2), repeat=3))
ALL = tuple(product(range(3), repeat=3))
FIVE = ((0, 0, 0), (0, 0, 1), (0, 1, 2), (2, 0, 2), (2, 1, 1))
OMIT = {0: 1, 1: 5, 2: 1, 4: 2, 7: 1}


def instruments():
    """Match both first outlets and the three D writer orders on each placement."""
    native, _ = READ["archive"]()
    labs = json.loads(decompress((FOUR / "books.json.gz").read_bytes()))
    orders = {}
    for lab in labs:
        seen = set()
        cell = lab["cells"][3]
        for row, (cfg, gates, sides) in zip(lab["rows"], D["coverage"](), strict=True):
            if gates[3] or sides[3]:
                continue
            writers = [
                bytes.fromhex(row["words"][str(cell[k])]) for k in ("eu", "e0", "e1")
            ]
            assert all(sum(x % 8 >= 3 for x in word[:2]) == 1 for word in writers)
            bits = tuple(int(word[0] % 8 >= 3) for word in writers)
            assert orders.setdefault(cfg[3], bits) == bits == cfg[3]
            seen.add(bits)
        assert seen == set(PAD)
    return native, orders


def projections(v, f, pad, native, orders):
    """Decode only from D's order and the requested first receipt at A, B, C."""
    cfg = D["lift"](v, f, *pad)
    u, a, b = orders[cfg[3]]
    r, p, q = u, a ^ u, b ^ u
    assert (r, p, q) == pad
    # Every direct product, even on a source using dependent extra orders.
    for label in D["AXES"][:-1]:
        signs = [
            native[j, cfg[j], 0, side] for j, side in enumerate(D["context"](label))
        ]
        assert sum(signs) % 2 == (f.bit_count() + (v & label).bit_count()) % 2
    table = []
    for i in range(3):
        bits = []
        for k in range(3):
            bit = native[i, cfg[i], int(k == 2), int(k != 0)]
            bits.append(bit ^ (r if not i else 0) ^ (0, p, q)[k])
        assert bits == [(m >> i) & 1 for m in (f, f ^ v, f ^ Q["rotate"](v))]
        table.append(bits)
    return {s: tuple(table[i][k] for i, k in enumerate(s)) for s in ALL}


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def inverse(rows):
    """Solve (M^T M) L = M^T and verify L M = I over the rationals."""
    columns = tuple(zip(*rows, strict=True))
    aug = [tuple(dot(v, w) for w in columns) + v for v in columns]
    n = len(columns)
    for i in range(n):
        assert aug[i][i] > 0
        aug[i] = tuple(F(x, aug[i][i]) for x in aug[i])
        for j in range(n):
            if i != j and aug[j][i]:
                aug[j] = tuple(
                    a - aug[j][i] * b for a, b in zip(aug[j], aug[i], strict=True)
                )
    left = [row[n:] for row in aug]
    for i, row in enumerate(left):
        assert all(dot(row, col) == int(i == j) for j, col in enumerate(columns))
    return left


def identify(tickets, table, settings):
    rows = [
        tuple(int(table[t][setting] == bits) for t in tickets)
        for setting in settings
        for bits in PAD
    ]
    left = inverse(rows)
    limit = F(1737, 340) if len(settings) == 5 else 4
    assert max(sum(map(abs, row)) for row in left) <= limit
    weights = tuple(F(count, 8 * tickets.total()) for count in tickets.values())
    readings = [dot(row, weights) for row in rows]
    assert sum(readings) == F(len(settings), 8)
    assert tuple(dot(row, readings) for row in left) == weights


def parity_mask(s):
    """Pull the requested V and V' columns back to a mask on the old split."""
    v = sum(1 << i for i, k in enumerate(s) if k == 1)
    w = sum(1 << i for i, k in enumerate(s) if k == 2)
    return v ^ sum(((Q["rotate"](1 << i) & w).bit_count() % 2) << i for i in range(3))


def all_groups(native):
    """Averaging orientations and extra orders leaves only one sign per setting."""
    examples = [
        (v, f.bit_count() % 2, D["lift"](v, f, *pad))
        for v, f, pad in product(range(8), range(8), PAD)
    ]
    for i, s in product(range(4), ALL):
        chosen = [
            (j, int(k == 2), int(k != 0))
            for j, k in zip((j for j in range(4) if j != i), s, strict=True)
        ]
        seen = {(v, z): set() for v, z in product(range(8), range(2))}
        for v, z, cfg in examples:
            answer = cfg[i] + tuple(
                native[j, cfg[j], gate, side] for j, gate, side in chosen
            )
            seen[v, z].add(answer)
        plus, minus = seen[0, 0], seen[0, 1]
        assert len(plus) == len(minus) == 32 and plus.isdisjoint(minus)
        mask = sum(j for j in (1, 2, 4) if seen[j, 0] == minus)
        for (v, z), observed in seen.items():
            assert observed == (plus, minus)[(z + (v & mask).bit_count()) % 2]


def controls(axis, minus, tickets, table):
    cells = sorted({(v, f.bit_count() % 2) for v, f in tickets})
    if axis == "T":
        assert cells == [
            (1, int(minus)),
            (2, int(minus)),
            (5, int(not minus)),
            (6, int(not minus)),
            (7, 0),
            (7, 1),
        ]
    else:
        assert cells == [
            (v, ((v & axis).bit_count() + minus) % 2) for v in (1, 2, 5, 6, 7)
        ]
    assert len(tickets) == 4 * len(cells)
    scale = F(1024, 8 * tickets.total())
    assert scale == (2 if axis == "T" else 4)
    characters = [
        tuple((-1) ** (z + (m & v).bit_count()) for v, z in cells) for m in range(8)
    ]
    assert {parity_mask(s) for s in ALL} == set(range(8))
    for s in ALL:
        for (v, z), sign in zip(cells, characters[parity_mask(s)], strict=True):
            answers = {
                table[w, f][s] for w, f in tickets if w == v and f.bit_count() % 2 == z
            }
            assert answers == {b for b in PAD if (-1) ** sum(b) == sign}

    # A setting short of the claimed minimum. Repeats give fewer masks.
    size = len(cells) - 2
    witness = {}
    for h in product(range(-2, 3), repeat=len(cells)):
        if sum(h) or not any(h):
            continue
        values = [sum(a * b for a, b in zip(h, row)) for row in characters]
        if max(values) >= 4:
            zeros = [i for i, x in enumerate(values) if not x]
            for masks in combinations(zeros, size):
                witness[masks] = (h, values.index(max(values)))
    assert set(witness) == set(combinations(range(8), size))
    for masks, (h, detected) in witness.items():
        # Units of 1/1024. Add to 000 and subtract from 100.
        delta = {t: h[cells.index((t[0], t[1].bit_count() % 2))] for t in tickets}
        assert sum(delta.values()) == 0
        assert all(scale * tickets[t] >= abs(delta[t]) for t in tickets)
        for s in ALL:
            net = Counter()
            for t, d in delta.items():
                net[table[t][s]] += d
            if parity_mask(s) in masks:
                assert not any(net.values())
            if parity_mask(s) == detected:
                assert sum(d for bits, d in net.items() if sum(bits) % 2 == 0) >= 8


def outside_support(native):
    """Perturb the dense positive T alternative of four/PANELS.md at mask 2."""
    assert [parity_mask(s) for s in FIVE] == [0, 4, 3, 6, 1]
    signed = (0, 2, 5, 0, 0, -4, -1, 2)
    alt = Counter()
    for v, f, pad in product(range(8), range(8), PAD):
        z = (-1) ** f.bit_count()
        weight = 1 + 8 * max(0, z * signed[v]) + z * (-1) ** (v >> 1 & 1)
        alt[D["lift"](v, f, *pad)] += weight
    assert len(alt) == 512 and min(alt.values()) >= 0 and alt.total() == 4096
    ref = Counter(D["enroll"]("T"))
    assert ref.total() == 512 and any(x not in ref and n for x, n in alt.items())

    def dist(source, s):
        out = Counter()
        for cfg, n in source.items():
            answer = cfg[3] + tuple(
                native[j, cfg[j], int(k == 2), int(k != 0)] for j, k in enumerate(s)
            )
            out[answer] += F(n, source.total())
        return out

    for s in FIVE:
        assert dist(alt, s) == dist(ref, s)
    for source, target in ((ref, F(1, 4)), (alt, F(5, 16))):
        test = dist(source, (0, 1, 0))
        assert sum(n for b, n in test.items() if (b[1] + sum(b[3:])) % 2 == 0) == target
    print(
        "Allow other tickets on positive T: same five tables, D010 gives 1/4 or 5/16."
    )


def spin(native):
    """Reconstruct the five signed means and the extra T witness on fresh copies."""
    sharp = (
        (4, -2, -2, -2, -2),
        (-2, 4, -2, 1, 1),
        (-2, -2, 4, 1, 1),
        (-2, 1, 1, 4, -2),
        (-2, 1, 1, -2, 4),
    )
    for i, axis in enumerate(D["AXES"]):
        for minus in (False, True):
            tickets = list(D["enroll"](axis, minus))
            means = []
            for label in D["AXES"][:-1]:
                sides = D["context"](label)
                score = sum(
                    (-1)
                    ** sum(native[j, cfg[j], 0, side] for j, side in enumerate(sides))
                    for cfg in tickets
                )
                means.append(F(score * (-1) ** minus, len(tickets)))
            if axis == "T":
                assert [8 * m for m in means] == [2, 2, -4, 5, -7]
            else:
                assert tuple(4 * m for m in means) == sharp[i]
    print("Five sharp settings and the T witness agree at both poles.")


def main():
    native, orders = instruments()
    all_groups(native)
    outside_support(native)
    table = {}
    for axis, minus in product(D["AXES"], (False, True)):
        for v, f in set(Q["enroll"](axis, minus)):
            for pad in PAD:
                readings = projections(v, f, pad, native, orders)
                assert table.setdefault((v, f), readings) == readings
        tickets = Counter(Q["enroll"](axis, minus))
        identify(tickets, table, FIVE)
        if axis != "T":
            four = [s for i, s in enumerate(FIVE, 1) if i != OMIT[axis]]
            identify(tickets, table, four)
        controls(axis, minus, tickets, table)
    print(
        "Known supports: 4 settings per sharp pole, 5 for T. All shorter mask lists checked."
    )
    spin(native)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
