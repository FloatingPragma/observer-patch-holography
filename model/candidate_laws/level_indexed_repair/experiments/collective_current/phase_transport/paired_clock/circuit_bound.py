"""Shortest closed two-site meeting cycle in complementary three-door traffic."""

from collections import defaultdict
from functools import cache
from itertools import product
from pathlib import Path
from runpy import run_path


LAB = run_path(str(Path(__file__).with_name("circuit_run.py")))
A, B, C = LAB["A"], LAB["B"], LAB["C"]
ALL = frozenset(range(1, 7))


@cache
def neighbours(x):
    return tuple(LAB["step"](x, i) for i in range(3))


@cache
def options(x, phase, double):
    """For each possible next set of destinations, the allowed base masks."""
    possibilities = defaultdict(set)
    for base in ALL:
        paid = base ^ (7 if phase >= 2 else 0)
        if double and paid.bit_count() != 1:
            continue
        j, = (i for i in range(3) if not (paid >> i & 1) and paid >> ((i-1) % 3) & 1)
        doors = (j, (j+1) % 3) if double else (j,)
        ends = tuple(sorted(neighbours(x)[i] for i in doors))
        possibilities[ends].add(base)
    return possibilities


def possible(x, domains):
    """Necessary local balance. Leave unvisited neighbours unrestricted."""
    low = high = 0
    for i, y in enumerate(neighbours(x)):
        incoming = {m >> i & 1 for m in domains.get(y, ALL)}
        low += min(incoming)
        high += max(incoming)
    odd = sum(x) % 3
    return any(low <= (m.bit_count() if odd else 3-m.bit_count()) <= high
               for m in domains.get(x, ALL))


def search(period, other):
    """Relaxation. Count partial routes and return whether any path survives."""
    cone = [{A}]
    for _ in range(period):
        cone.append({w for x in cone[-1] for w in neighbours(x)})
    count = 0

    def go(t, x, y, domains):
        nonlocal count
        count += 1
        if t == period:
            return True
        sites = (x,) if x == y else (x, y)
        moves = [options(w, t % 4, x == y).items() for w in sites]
        for choice in product(*moves):
            p, q = sorted(z for ends, _ in choice for z in ends)
            if p not in cone[period-t-1] or q not in cone[period-t-1]:
                continue
            if t+1 == other and (p != q or p == A):
                continue
            if t+1 < period and (t+1) % 4 == 0 and p == q == A:
                continue
            changed = set()
            trial = domains.copy()
            for w, (_, masks) in zip(sites, choice, strict=True):
                old = domains.get(w, ALL)
                current = old & masks
                if not current:
                    break
                if current != old:
                    trial[w] = current
                    changed.update((w, *neighbours(w)))
            else:
                if all(possible(w, trial) for w in changed) and go(t+1, p, q, trial):
                    return True
        return False

    accepted = go(0, A, A, {A: frozenset({1})})
    return accepted, count


def verify_tile():
    step, ordinary = LAB["step"], LAB["ordinary"]
    for x, mask in LAB["MASKS"].items():
        assert mask in ALL
        for t in (sum(x) % 3, 2+sum(x) % 3):
            incoming = 0
            for y in neighbours(x):
                h, n = ordinary(y, (t-1) % 4)
                incoming += x in [step(y, h+i) for i in range(n)]
            assert incoming == ordinary(x, t)[1]
    for j, q in product(range(4), range(8)):
        f = LAB["offsets"](j, q, 38)
        for t in range(-2, 39):
            for x in set(f[t]) | set(f[t-2]):
                _, n = ordinary(x, t % 4)
                assert 0 <= n+f[t][x]-f[t-2][x] <= 3
            assert f[t].total() == q.bit_count()+(q >> 2)
            joints = {x for x in f[t] if f[t][x] == 2}
            predicted = set()
            if q & 3 == 3:
                if (t-4*j) % 16 == 0:
                    predicted.add(A)
                if (t-4*j) % 16 == 3:
                    predicted.add(B)
            if q & 4 and t % 4 == 0:
                predicted.add(C)
            assert joints == predicted
        if q & 3 == 3:
            assert f[16] == f[0]
            assert f[17] == f[1]
    return True


def verify_trains():
    """Disjoint phase lifts, closing dates and the shortest return path."""
    step, ordinary = LAB["step"], LAB["ordinary"]
    single = [LAB["offsets"](j, 3, 38) for j in range(4)]
    single.append(LAB["offsets"](0, 4, 38))
    for mask in range(32):
        f = LAB["offsets"](4, mask, 38)
        for t in range(-4, 39):
            joint = {}
            for i, phase in enumerate(single):
                if mask >> i & 1:
                    assert joint.keys().isdisjoint(phase[t])
                    joint.update(phase[t])
            assert joint == f[t]
            if t >= -2:
                for x in set(f[t]) | set(f[t-2]):
                    assert 0 <= ordinary(x, t % 4)[1]+f[t][x]-f[t-2][x] <= 3
        assert f[0] == f[16] and f[1] == f[17]
        assert not f[-2][A] and not f[-3][B]
        for k in range(1, 10):
            t = 4*k-5
            a = (mask >> ((k-1) % 4)) & 1
            b = (mask >> ((k-2) % 4)) & 1
            for x, u, bit in ((B, t, b), (A, t+1, a)):
                assert ordinary(x, u % 4)[1] == 1
                assert not f[u-2][x] and not f[u+2][x]
                assert f[u][x] == 2*bit
            if b:
                paths = [(B,)]
                for s in range(t, t+3):
                    extended = []
                    for path in paths:
                        x = path[-1]
                        h, n = ordinary(x, s % 4)
                        for i in range(f[s-2][x], n+f[s][x]):
                            extended.append((*path, step(x, h+i)))
                    paths = extended
                assert [p for p in paths if p[-1] == A] == (
                    [] if a else [(B, (-1, 1), (0, 1), A)])
    return True


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    verify_tile()
    verify_trains()
    for period in (8, 12):
        for other in range(3, period//2+1):
            accepted, visited = search(period, other)
            print(period, other, accepted, visited)
            assert not accepted
