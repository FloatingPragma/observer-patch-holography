"""Count rooted completions and read the early paid tickets of the twelve-station ring."""

from collections import Counter, defaultdict, deque
from itertools import product
from pathlib import Path
import gzip
import json

HERE = Path(__file__).resolve().parent
T = ((2, 1), (1, 1))
IDENTITY = ((1, 0), (0, 1))


def mul(a, b):
    return tuple(
        tuple(sum(x * y for x, y in zip(row, col, strict=True)) for col in zip(*b))
        for row in a
    )


def det(a):
    return a[0][0] * a[1][1] - a[0][1] * a[1][0]


def power(n):
    mat = IDENTITY
    for _ in range(n):
        mat = mul(mat, T)
    return mat


def predicted(n, positive):
    starts = [(1, 0) if value else (1, 1) for value in positive[:2]]
    ends = [(0, 1) if value else (1, 0) for value in positive[2:]]
    left = (starts[0], mul([starts[1]], T)[0])
    # The matrix is symmetric, so T e_2 transposed is e_2 transposed T.
    right = tuple(zip(mul([ends[0]], T)[0], ends[1]))
    assert det(left) in (-1, 1, 2) and det(right) in (-1, 1, 2)
    return tuple(zip(*mul(mul(left, power(n - 4)), right)))


def completions(prefix, n):
    # Last arrows 0,1,2 go left, right and to the rim, respectively.
    if (1, 0) in zip(prefix, prefix[1:]):
        return 0
    counts = {prefix[-1]: 1}
    for _ in range(n - len(prefix)):
        counts = {
            j: sum(v for i, v in counts.items() if (i, j) != (1, 0)) for j in range(3)
        }
    valid = sum(v for i, v in counts.items() if (i, prefix[0]) != (1, 0))
    return valid - int(len(set(prefix)) == 1 and prefix[0] in (0, 1))


def inspect():
    data = json.loads(gzip.decompress((HERE / "level202.json.gz").read_bytes()))
    ring, sides, names, motors, meters = (
        data[k] for k in ("ring", "sides", "homes", "motors", "meters")
    )
    near = {int(u): r[0] for u, r in data["chart"].items()}
    incoming = {int(u): r[1] for u, r in data["chart"].items()}
    n = len(ring)
    assert n == 12 and ring[:4] == [32670721, 33358336, 33363969, 33360896]
    assert meters == sides[2:4] == [33363974, 33360903]
    positive = []
    for i, u in enumerate(ring):
        assert set(near[u]) & set(ring) == {ring[i - 1], ring[(i + 1) % n]}
        assert set(near[u]) - set(ring) == {sides[i]}
        positive.append(
            near[u][(near[u].index(ring[i - 1]) + 1) % 3] == ring[(i + 1) % n]
        )
    assert positive[:4] == [False, True, True, True]
    assert all(sides.count(u) == 1 for u in meters)
    words = [bytes.fromhex(w) for w in data["words"]]

    def read_run(pages, source):
        got, sent = Counter(), Counter()
        ticks = Counter()
        local = defaultdict(deque)
        hit = None
        for u, key in zip(names, pages, strict=True):
            for byte in words[key]:
                assert 0 <= byte < 6
                if byte < 3:
                    v = near[u][byte]
                    sent[u, v] += 1
                    assert u in (*motors, *ring[:-1])
                    if u in ring:
                        local[u].append(("pay", v))
                else:
                    v = incoming[u][byte - 3]
                    got[v, u] += 1
                    if v not in motors:
                        local[u].append(("get", v))
                    if u in meters:
                        j = meters.index(u)
                        if v == motors[j]:
                            ticks[u] += 1
                        else:
                            assert v == ring[2 + j] and hit is None
                            hit = (2 + j, ticks[u] - 1)
        assert got == sent and set(ticks) == set(meters) and set(ticks.values()) == {5}
        for m in motors:
            assert all(sent[m, v] == 5 for v in near[m])
        path = [] if source is None else [ring[source]]
        while path and local[path[-1]]:
            step, v = local[path[-1]].popleft()
            assert step == "pay" and local[v].popleft() == ("get", path[-1])
            path.append(v)
        assert not any(local.values())
        assert not path or len(path) <= 5
        if hit:
            assert path[-1] == sides[hit[0]] and hit[1] == len(path) - 1
        return hit

    for g in data["groups"].values():
        assert read_run(g["blank"], None) is None
        assert [read_run(r, s) for s, r in zip((2, 3), g["direct"], strict=True)] == [
            (2, 1),
            (3, 1),
        ]
        counts = [[0, 0] for _ in range(2)]
        independent = [[0, 0] for _ in range(2)]
        for prefix, rows in zip(product(range(3), repeat=4), g["runs"], strict=True):
            ready = []
            for i, letter in enumerate(prefix):
                u = ring[i]
                prev = (ring[i - 1], ring[i + 1], sides[i])[letter]
                ready.append(near[u][(near[u].index(prev) + 1) % 3])
            for s, r in enumerate(rows):
                arrival = read_run(r, s)
                for dest in (2, 3):
                    shortest = dest - s + 1
                    did = arrival == (dest, shortest)
                    # An early arrival must use the unique monotone path, whose
                    # four or fewer native hands were all measured in this trial.
                    assert did == (
                        ready[s:dest] == ring[s + 1 : dest + 1]
                        and ready[dest] == sides[dest]
                    )
                    if did:
                        counts[dest - 2][s] += completions(prefix, n)
                        independent[dest - 2][s] += 3 ** (n - 4)
        assert counts == [[4181, 6765], [1597, 2584]] and det(counts) == -1
        assert tuple(map(tuple, counts)) == predicted(n, positive[:4])
        assert independent == [[19683, 59049], [6561, 19683]] and det(independent) == 0


def controls():
    assert predicted(6, (True,) * 4) == ((8, 21), (3, 8))
    # Directly count every recurrent six-ring opening, independently of T.
    from runpy import run_path

    roots = run_path(str(HERE.parents[1] / "read.py"))["roots"]()
    freq = Counter(tuple((v - 1) % 3 for v in h[:4]) for h in roots)
    for prefix in product(range(3), repeat=4):
        assert freq[prefix] == completions(prefix, 6)
    for n in (6, 7, 8, 12, 24):
        a = power(n)
        assert a[0][0] + a[1][1] - 2 == sum(
            completions(p, n) for p in product(range(3), repeat=4)
        )
    assert power(12)[0][0] + power(12)[1][1] - 2 == 103680
    signs = set()
    for orientations in product((False, True), repeat=4):
        small, large = (predicted(n, orientations) for n in (6, 24))
        assert det(small) == det(large)
        signs.add(det(small))
    assert signs == {-2, -1, 1, 2, 4}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    inspect()
    controls()
    print(
        "324 single-source exposures (two sources per prefix, two tail settings), plus direct and blank controls."
    )
    print(
        "Six-ring recurrent products 64 and 63; physical twelve-ring products 10803704 and 10803705."
    )
    print(
        "The native prefix test and directed completion count agree; independent-door product defects vanish."
    )
