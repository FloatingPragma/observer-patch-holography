"""Common preparations for erasure of signed turns or unnumbered paths."""

from collections import Counter
import gzip
from hashlib import sha256
from itertools import combinations, permutations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OM = run_path(str(HERE / "omission.py"))
LEAVES = (33, 7, 65)
HOMES = (0, *LEAVES)
ORDERS = OM["ORDERS"]
TURN = OM["D"]["sweep"]


def code(s):
    """Letter rotates with the next spoke, then three local digits."""
    doors = OM["PANEL"]["doors"]
    at = dict(zip(OM["SITES"], s, strict=True))
    start = LEAVES.index(doors["0"][at[0]])
    leaves = LEAVES[start:] + LEAVES[:start]
    return "ABC"[start] + "".join(
        str((at[u] - doors[str(u)].index(0)) % 3) for u in leaves
    )


def rotate(key, shift):
    return "ABC"[("ABC".index(key[0]) + shift) % 3] + key[1:]


def load():
    raw = gzip.decompress(OM["DOC"].read_bytes())
    assert sha256(raw).hexdigest() == OM["DIGEST"]
    openings = tuple(map(code, OM["OPENINGS"]))
    assert len(set(openings)) == len(openings) == 54
    assert all(u[-1] in "02" for u in openings)
    samples = {}
    for order, bank in zip(ORDERS, json.loads(raw)[: len(ORDERS)], strict=True):
        samples[order] = dict(zip(openings, OM["read"](list(order), bank), strict=True))
    return samples


def measure(path):
    return len(path), path[-1][0]


def unnumbered(path):
    return tuple(u for u, _ in path)


# Inputs are numbered relative to (A,0,B). Set each row to zero and
# remove the named orbits for all three rotations before the next row.
PROOF = (
    (1, (1, -1), ("B210", "B220"), ()),
    (1, (-1, 0), ("C100", "C200"), ()),
    (0, (0, -1), (), ("C120",)),
    (0, (1, 2), (), ("A020",)),
    (0, (0, 2), (), ("B202",)),
    (0, (0, 1), ("A022", "C002"), ()),
    (0, (1, 1), ("A222",), ()),
    (0, (2, 0), ("A000",), ()),
    (1, (0, 2), (), ("C010",)),
    (0, (1, 0), ("A212",), ("A012",)),
    (1, (0, -1), ("C110",), ("A102",)),
    (1, (0, 1), ("B212",), ("C110",)),
)


def necessity(samples):
    alive = set(samples[0,])
    groups = {u: {u} for u in alive}
    for j, event, plus, minus in PROOF:
        removed = set()
        for shift, a in enumerate(LEAVES):
            b = LEAVES[(shift + 1) % 3]
            order = a, 0, b
            keep = order[:j] + order[j + 1 :]
            lhs, rhs = set(), set()
            for u in alive:
                full = samples[order][u]
                erased = tuple(map(TURN, full[:j] + full[j + 1 :]))
                direct = tuple(map(TURN, samples[keep][u]))
                if erased != direct:
                    if erased == event:
                        lhs.add(u)
                    if direct == event:
                        rhs.add(u)
            assert lhs == {rotate(x, shift) for x in plus}
            assert rhs == {rotate(x, shift) for x in minus}
            if lhs and rhs:
                (x,) = lhs
                (y,) = rhs
                joint = groups[x] | groups[y]
                for z in joint:
                    groups[z] = joint
            else:
                removed |= lhs | rhs
        alive -= removed
    result = {tuple(sorted(groups[x])) for x in alive}
    for shift in range(3):
        for group in (("A112",), ("A122",), ("A012", "C102", "B110", "A212")):
            assert tuple(sorted(rotate(x, shift) for x in group)) in result
    assert len(result) == 9 and len(alive) == 18
    return result


def columns(samples):
    """Read the sufficiency table directly on every full order and rotation."""
    for shift, a in enumerate(LEAVES):
        b, c = LEAVES[(shift + 1) % 3], LEAVES[shift - 1]
        for order in permutations(HOMES):
            for name, left, right in (
                ("A012", ((4, b), (1, a)), ((2, b), (3, a))),
                ("C102", ((2, c), (3, a)), ((2, a), (3, c))),
                ("B110", ((2, b), (3, c)), ((2, c), (3, b))),
                ("A212", ((2, a), (3, b)), ((4, b), (1, a))),
                ("A112", ((2, a), (1, a)), ((2, a), (1, a))),
                ("A122", ((2, a), (1, a)), ((2, a), (1, a))),
            ):
                u = rotate(name, shift)
                reading = dict(zip(order, map(measure, samples[order][u]), strict=True))
                expected = left if order.index(0) < order.index(a) else right
                assert (reading[0], reading[a]) == expected
                assert (reading[b], reading[c]) == ((1, b), (1, c))


def sufficiency(samples, groups):
    lookup = {}
    for order, by_start in samples.items():
        for row in by_start.values():
            for buyer, path in zip(order, row, strict=True):
                key = buyer, *measure(path)
                assert lookup.setdefault(key, unnumbered(path)) == unnumbered(path)
    for group in groups:

        def hist(order, keep, read=unnumbered):
            if not keep:
                return Counter({(): len(group)})
            return Counter(
                tuple(read(samples[order][u][order.index(b)]) for b in keep)
                for u in group
            )

        count = 0
        for order in ORDERS:
            for k in range(len(order)):
                for keep in combinations(order, k):
                    assert hist(order, keep) == hist(keep, keep)
                    count += 1
        assert count == 568

        def laws(read):
            return {
                frozenset(hist(order, HOMES, read).items())
                for order in permutations(HOMES)
            }

        assert len(laws(lambda p: (len(p), TURN(p)))) == 1
        assert len(laws(unnumbered)) == (1 if len(group) == 1 else 2)

        def second(path):
            u, d = path[-1]
            return int((d - OM["PANEL"]["doors"][str(u)].index(0)) % 3 == 2)

        positive = hist((0,), (0,), TURN)[(1,)]
        errors = [
            hist((0, a), (a,), second)[(1,)] - hist((a,), (a,), second)[(1,)]
            for a in LEAVES
        ]
        assert sum(errors) == len(group) - 2 * positive
        for shift, a in enumerate(LEAVES):
            c = LEAVES[shift - 1]
            event = ((2, c), (3, a))
            x = hist((0, a), (0, a), measure)[event]
            y = hist((a, 0), (0, a), measure)[event]
            assert (x, y) == (int(rotate("A012", shift) in group), 0)
            if rotate("A012", shift) in group:
                assert errors[shift:] + errors[:shift] == [-1, 2, 1]
                assert hist((0, a), (0, a), TURN) == {
                    (1, 0): 1,
                    (0, 0): 1,
                    (0, -1): 1,
                    (0, 1): 1,
                }
    print("18 supported openings, six point masses and three uniform quartets")
    print("All 568 erasures on each vertex pass on full unnumbered paths")


def middle_only(samples):
    """Three equalities of distributions suffice for work and terminal home."""
    pivots = {}
    for shift, a in enumerate(LEAVES):
        b = LEAVES[(shift + 1) % 3]
        full, short = samples[a, b, 0], samples[a, 0]
        rows = Counter()
        for i, u in enumerate(sorted(full)):
            x = tuple(map(measure, full[u][::2]))
            y = tuple(map(measure, short[u]))
            rows[x] ^= 1 << i
            rows[y] ^= 1 << i
        for row in rows.values():
            while row:
                j = row.bit_length() - 1
                if j not in pivots:
                    pivots[j] = row
                    break
                row ^= pivots[j]
    assert len(pivots) == 45
    print("Work and terminal home, three middle deletions, rank at least 45")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    data = load()
    columns(data)
    sufficiency(data, necessity(data))
    middle_only(data)
