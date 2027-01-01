"""An exact first-reunion bound and an exhaustive two-branch survey on stripe tables."""

from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
ROUTES = run_path(str(HERE.parent / "routes.py"))


def tiles():
    """Each cut records four bits for first-visit payments across the cut."""
    key = {tuple(int((i-h) % 3 < n) for i in range(3)): (h, n)
           for h in range(3) for n in (1, 2)}
    graph = defaultdict(list)
    for left, right in product(product(range(2), repeat=4), repeat=2):
        a, b, c, d = left
        e, f, g, h = right
        # The two horizontal payments stay on this stripe.
        for p, q in product(range(2), repeat=2):
            even = key.get((p, e, b))
            odd = key.get((q, d, g))
            if even and odd and even[1]+q+c+h == 3 and odd[1] == p+a+f:
                graph[left].append((right, even, odd))
    return graph


def tables(m):
    """Emit the least cyclic word for each orbit with its number of distinct starts."""
    graph = tiles()

    def extend(start, here, n, word, even, odd):
        for v, e, o in graph[here]:
            if n == 1:
                if v != start or any(word[i:]+word[:i] < word for i in range(1, m)):
                    continue
                weight = next(i for i in range(1, m+1) if word[i:]+word[:i] == word)
                yield (even+(e,), odd+(o,)), weight
            elif v >= start:
                yield from extend(start, v, n-1, word+(v,), even+(e,), odd+(o,))

    for v in graph:
        yield from extend(v, v, m, (v,), (), ())


def reunion(table, sign, t, b):
    """First meeting from any phase and stripe, including transient starts."""
    m = len(table[0])
    x = y = origin = (t % 2 - b, b)
    walk = ROUTES["walk"]
    for i in range(4*m-3):
        x = walk(table, sign, t+i, x)
        y = walk(table, sign, t+i, y, i == 0)
        if x == y:
            return i+1, x[0]-origin[0], x[1]-origin[1]
    return None


def cycles(table, sign):
    """Only starts on cycles of the first door can be repeated meetings."""
    m = len(table[0])
    first, second = [], []
    for t in range(4):
        for b, (h, n) in enumerate(table[t % 2]):
            h = h + (n if t < 2 else 0) - int(sign < 0)
            for edges, side in ((first, h), (second, h+sign)):
                x, y = ROUTES["step"][side % 3]
                if t % 2:
                    x, y = -x, -y
                edges.append((((t+1) % 4)*m + (b+y) % m, x, y))

    live = set(range(4*m))
    while True:
        image = {first[i][0] for i in live}
        if len(live) == len(image):
            break
        live = image
    returns = {}
    for i in live:
        j, x, y = first[i]
        k, a, b = second[i]
        length = 1
        while k not in live:
            k, da, db = first[k]
            j, dx, dy = first[j]
            a, b = a+da, b+db
            x, y = x+dx, y+dy
            length += 1
        if (j, x, y) == (k, a, b):
            assert length <= 4*m-3
            returns[i] = j, length, x, y

    found = {}
    for start in returns:
        j, nodes = start, []
        while j in returns and j not in nodes:
            nodes.append(j)
            j = returns[j][0]
        if start == j and start == min(nodes):
            key = tuple(divmod(i, m) for i in nodes)
            found[key] = tuple(map(sum, zip(*(returns[i][1:] for i in nodes))))
    return found


def survey(m):
    cases, periods = Counter(), Counter()
    for table, weight in tables(m):
        for sign in (-1, 1):
            hits = cycles(table, sign)
            rest = any(x == y == 0 for n, x, y in hits.values())
            flight = any(x or y for n, x, y in hits.values())
            if rest and flight:
                assert sorted((len(key), n, abs(x), y) for key, (n, x, y) in hits.items()
                              if x or y) == [(1, 8, 3, 0)]
                assert all(len(key) == 1 and n == 4 for key, (n, x, y) in hits.items()
                           if x == y == 0)
            cases[rest, flight] += weight
            for key, (n, x, y) in hits.items():
                periods[len(key), n, x, y] += weight
    return cases, periods


if __name__ == "__main__":
    for m in (2, 4, 6, 8):
        print(m, survey(m), flush=True)
    for row in (run_path(str(HERE.parent / "moving.py"))["TABLE"], LAB["TABLE"]):
        for sign in (-1, 1):
            print(len(row[0]), sign, cycles(row, sign))
