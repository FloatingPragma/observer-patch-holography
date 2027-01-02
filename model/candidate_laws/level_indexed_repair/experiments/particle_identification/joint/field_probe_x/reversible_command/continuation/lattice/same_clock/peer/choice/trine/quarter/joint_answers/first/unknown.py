"""Which straight measurements predict a delayed turn with unknown source frequencies?"""

from collections import Counter
from itertools import product, permutations, combinations_with_replacement
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "read.py"))
SPLITS = (1, 2, 5, 6, 7)


def forecast(straight, second, third, swapped):
    """All inputs and outputs are histograms, never matched individual tickets."""
    out = Counter()
    for (b, a, c), n in straight.items():
        if b < 0 or a > 0:
            out[b, a, c] += n
    for (a, b, c), n in swapped.items():
        if b > 0 and a < 0:
            out[b, a, c] += n
    for weight, records in ((1, second), (-1, third)):
        for (a, b, c), n in records.items():
            if b < 0:
                out[b, a, c] += weight * n
    return out


def record_map(base):
    # Use doors to put the three signs back in pair order.
    root = str(base["root"])
    doors = (5, 3, 4) if root == "1028" else (4, 3, 5)
    records = {}
    for v, t, s in product(range(8), repeat=3):
        word = base["records"][f"{v}{t}0{s}"][root]
        arrivals = {
            b % 8: 1 - 2 * int(b // 8 == 7) for b in bytes.fromhex(word) if b % 8 >= 3
        }
        records[v, t, s] = tuple(arrivals[d] for d in doors)
    out = {}
    for perm in permutations(range(3)):
        for s in range(8):
            key = tuple(s & (1 << perm.index(i)) for i in range(3))
            table = {}
            for v, t in product(range(8), repeat=2):
                new = sum(((t >> i) & 1) << j for j, i in enumerate(perm))
                result = records[v, new, s]
                table[v, t] = tuple(result[perm.index(i)] for i in range(3))
                assert table[v, t] == tuple(
                    (-1) ** (((t >> i) & 1) + (v & k).bit_count())
                    for i, k in enumerate(key)
                )
            assert out.setdefault(key, table) == table
    assert len(out) == 34
    return out


def indicators(table, inputs):
    return [
        tuple(int(table[i] == label) for i in inputs)
        for label in sorted(set(table.values()))
    ]


def add(basis, row):
    # Eliminate over the rationals, cross-multiplying rather than rounding.
    for i, x in enumerate(row):
        if x:
            if i not in basis:
                basis[i] = row
                return True
            r = basis[i]
            row = tuple(r[i] * a - x * b for a, b in zip(row, r, strict=True))
            return add(basis, row)
    return False


def needed(early, late, out):
    inputs = list(product(SPLITS, range(8)))
    sets = [indicators(t, inputs) for t in out.values()]
    first, goal = indicators(early, inputs), indicators(late, inputs)
    tests = 0
    for a, b in combinations_with_replacement(sets, 2):
        basis = {}
        for row in first + a + b:
            add(basis, row)
        assert any(add(basis, row) for row in goal)
        tests += 1
    assert tests == 595
    return tests


def counts(table, indices):
    return Counter(table[i] for i in indices)


def audit(base, local):
    out = record_map(base)

    def signs(w):
        return tuple(1 - 2 * int(b // 8 == 7) for b in bytes.fromhex(w) if b % 8 >= 3)

    early, late = [
        {
            (v, t): signs(w)
            for (v, t, turn, hold), w in local.items()
            if turn == g and not hold
        }
        for g in (0, 1)
    ]
    assert len(early) == len(late) == 64

    def predict(pool):
        return forecast(
            counts(early, pool),
            *(counts(out[k], pool) for k in ((2, 0, 0), (4, 0, 0), (0, 0, 1))),
        )

    failed = Counter()
    for v, t in early:
        if predict([(v, t)]) != counts(late, [(v, t)]):
            failed[v] += 1
    assert failed == {3: 4, 4: 4}
    # Without sign reassignment two preparations look identical.
    for outside in (False, True):
        if outside:
            pools = [
                [(v, t) for v, t in early if ((t & 1) ^ (v.bit_count() % 2)) == k]
                for k in range(2)
            ]
            permitted = out.values()
        else:
            pools = [[(v, t) for t in (0, 2, 4, 6)] for v in (1, 5)]
            permitted = (
                table
                for key, table in out.items()
                if all(k in (0, 1 << i) for i, k in enumerate(key))
            )
        for table in (early, *permitted):
            assert counts(table, pools[0]) == counts(table, pools[1])
        assert F["variation"](*(counts(late, p) for p in pools)) == F["F"](1, 2)
    return early, late, out


def main():
    panels = F["SRC"]["archive"](HERE / "books.json.gz", F["DIGEST"])
    earlier = None
    for base, panel in zip(F["SRC"]["A"]["archive"](), panels, strict=True):
        local = {
            (int(v), int(t), int(g), int(h)): trials[-1][0][str(base["root"])]
            for (v, t, g, h), trials in panel["trials"].items()
        }
        results = audit(base, local)
        if earlier is None:
            print("Insufficient pairs of extra settings:", needed(*results))
            earlier = results
        assert earlier == results
    print(
        "All three mounts. All 40 enrolled point masses and the eight at split zero predicted. Two alias controls passed."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
