"""Read the two split reports and test one common six-outcome model."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import prod
from pathlib import Path
from runpy import run_path

D = run_path(str(Path(__file__).with_name("disclosure.py")))
SIGNS = (-1, 1)
signs = D["signs"]


def read(base, name, answers):
    """Read the direct Z comparison. Use other settings only to audit forecasts."""
    zbook = base["records"][name + "0"]
    cells = base["cells"]
    turn = int(name[-1])
    whole = base["mount"][0] == 4
    a, b, u = answers[0]
    first = (b, a, u) if whole else (a, b, u)
    pairs = tuple(signs(zbook[str(cell["v"])]) for cell in cells)
    assert tuple(second for _, second in pairs) == first
    d = tuple(int(x != y) for x, y in pairs)
    h = d[0] ^ d[1]
    z, m = a * b * u, a * b * pairs[2][0]
    n = m * (-1) ** h
    assert m == prod(answers[4]) and n == prod(answers[7])

    # A comparison with the unused relay, accessible on its very first receipt.
    relay = str(cells[turn]["r0" if turn else "r1"])
    r = signs(zbook[relay])[0]
    assert n == z * first[turn] * r

    for setting in range(8):
        books = base["records"][name + str(setting)]
        assert signs(books[relay])[0] == r
        for j, cell in enumerate(cells):
            left, right = (signs(books[str(cell[k])]) for k in "uv")
            assert (right[0], left[0]) == pairs[j]
            if (setting >> j) & 1:
                assert left == pairs[j][::-1]
            else:
                assert right == pairs[j]
    return (a, b, z, m), d, h, r


def restore(triple, turn, rotate):
    """One conditional law of instructions for every pole at this gate order."""
    z, m, h = triple
    c = int(z != m)
    assert c or h
    choices = (1, 2) if h else (3,)
    weights = Counter()
    for low, p, q in product(choices, SIGNS, SIGNS):
        split = low + 4 * c
        if turn:
            split = rotate(rotate(rotate(split)))
        first = int(p < 0) + 2 * int(q < 0) + 4 * int(z * p * q < 0)
        weights[f"{split}{first}{turn}"] += F(1, 4 * len(choices))
    assert weights.total() == 1
    return weights


def panel(base, data, turn, device):
    pools = []
    for axis in (0, 1 if turn else 4):
        pool = []
        for s in SIGNS:
            keys = [f"{v}{x}{turn}" for v, x in device["enroll"](axis, s < 0)]
            assert len(keys) == 32
            pooled = Counter()
            for k in keys:
                (_, _, z, m), d, h, _ = data[k]
                assert (z if axis == 0 else m) == s
                assert d[2] == (z != m)
                pooled[z, m, h] += 1
            counts = (8, 8, 16) if axis == 0 else (8, 16, 8)
            split = (s, -s) if axis == 0 else (-s, s)
            assert pooled == {
                (s, s, 1): counts[0],
                (*split, 1): counts[1],
                (*split, 0): counts[2],
            }
            restored = Counter()
            for triple, count in pooled.items():
                kernel = restore(triple, turn, device["rotate"])
                for name, p in kernel.items():
                    (_, _, z, m), _, h, _ = data[name]
                    assert (z, m, h) == triple
                    restored[name] += p * count
            assert restored == Counter(keys)
            pool += keys
        pools.append(pool)

    def tv(response):
        laws = [Counter(response(k) for k in pool) for pool in pools]
        return D["tv"](*laws) / 64

    def matched_n(k):
        return prod(signs(base["records"][k + "7"][str(base["root"])]))

    assert tv(lambda k: k) == F(1, 4)
    assert tv(lambda k: data[k][0]) == 0
    assert tv(matched_n) == 0
    assert tv(lambda k: data[k][2]) == F(1, 4)
    assert tv(lambda k: (data[k][0], data[k][3])) == F(1, 4)
    assert tv(lambda k: data[k][3]) == 0
    for i in (0, 1):
        assert tv(lambda k: data[k][1][i]) == F(1, 8)
    assert [sum(data[k][2] == 0 for k in pool) for pool in pools] == [32, 16]
    assert sum(data[k][2] == i for i, pool in enumerate(pools) for k in pool) == 80

    # Fixed setting and station. Give the reader its entire payment word.
    for setting in range(8):
        best = max(
            tv(lambda k: base["records"][k + str(setting)][site])
            for site in base["chart"]
        )
        assert best == F(1, 8)


def main():
    path = D["SOURCE"] / "device.py"
    assert sha256(path.read_bytes()).hexdigest() == D["DEVICE_DIGEST"]
    device = run_path(str(path))
    labs = D["archive"](D["SOURCE"], D["SOURCE_DIGEST"])
    late = D["archive"](D["SOURCE"] / "after", D["AFTER_DIGEST"])
    assert [b["mount"] for b in labs] == [[4, 1], [5, 1], [6, -1]]
    for base, after in zip(labs, late, strict=True):
        rows = D["read"](base, after)
        cells = base["cells"]
        expected = (
            (1566, 1563, 22, 21, 1559, 125)
            if base["mount"][0] == 4
            else (32674422, 32674421, 33363970, 33360901, 32674383, 33360927)
        )
        addresses = tuple(c[k] for c in cells[:2] for k in "uv")
        assert addresses + (cells[0]["r1"], cells[1]["r0"]) == expected
        data = {k: read(base, k, answers) for k, (answers, _) in rows.items()}
        for turn in (0, 1):
            panel(base, data, turn, device)
        print(
            base["mount"],
            "Both orders. Single book TV 1/8, parity TV 1/4, 80/128 correct.",
        )
    print("384 matched N predictions. Six cells recover all four instruction laws.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
