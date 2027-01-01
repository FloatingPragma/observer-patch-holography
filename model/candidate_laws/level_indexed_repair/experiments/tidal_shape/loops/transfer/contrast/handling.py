"""What if handling a larger intake changes a contact's delay?"""

from collections import defaultdict, deque
from gzip import decompress
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "read.py"))
CUT = LAB["CUT"]
add, reduce = CUT["add"], CUT["reduce_row"]


def width(words, close):
    u, i = close
    j = i
    while j >= 0 and words[u][j][0]:
        j -= 1
    assert 1 <= i-j <= 3
    return i-j


def forest(words, edges, *, types=None, handling=True, extra=None):
    # Subtract the receiver's handling term at each vertex. The new
    # edge cost has a base price and a term for the originating width.
    # Negative second indices label these terms, never contacts.
    adj = defaultdict(list)
    for x, y in edges:
        cost = {(x[0], y[0]): 1}
        k = width(words, x)
        if handling and k != 1:
            cost[x[0], -k] = 1
        if types is not None:
            # Negative first indices put the shared price variables last in elimination.
            cost[(-1, *types[x, y])] = 1
        if extra is not None:
            for term in extra(x, y):
                cost[(-2, *term)] = 1
        adj[x].append((y, cost, 1))
        adj[y].append((x, cost, -1))
    path, root, basis = {}, {}, {}
    for start in adj:
        if start in path:
            continue
        path[start], root[start] = {}, start
        todo = deque([start])
        while todo:
            x = todo.popleft()
            for y, cost, sign in adj[x]:
                z = add(path[x], cost, sign)
                if y not in path:
                    path[y], root[y] = z, start
                    todo.append(y)
                elif sign == 1:
                    reduce(add(z, path[y], -1), basis, True)
    return path, root, basis


def alternative(edges, words, split):
    """Exhibit a free T-R when allowed by the sign condition."""
    price = {(83, 114): -1, (110, 83): 1, (180, 141): -1, (184, 147): -1,
             (190, 227): 2, (227, 180): -1, (272, 223): 1}
    latency = {(112, 2): 1, (180, 2): 1}
    if split:
        price.update({(180, 223): -1, (223, 176): 1})
        latency[223, 2] = -1
    assert sum(price.get(k, 0)*v for k, v in LAB["DELTA"].items()) == 1
    adj = defaultdict(list)
    for x, y in edges:
        q = price.get((x[0], y[0]), 0) + latency.get((x[0], width(words, x)), 0)
        adj[x].append((y, q))
        adj[y].append((x, -q))
    value = {}
    for start in adj:
        if start in value:
            continue
        value[start] = 0
        stack = [start]
        while stack:
            x = stack.pop()
            for y, q in adj[x]:
                if y not in value:
                    value[y] = value[x]+q
                    stack.append(y)
                assert value[y] - value[x] == q


def test(words, edges, split):
    path, root, basis = forest(words, edges)
    for u in (0, 5):
        for k in (2, 3):
            assert not reduce({(u, -k): 1}, basis)
    for u in (112, 180):
        assert not reduce(add(LAB["DELTA"], {(u, -2): 1}, -1), basis)
    if split:
        assert not reduce(add(LAB["DELTA"], {(223, -2): 1}), basis)
    alternative(edges, words, split)
    same = changed = same_payer = both = 0
    for u in (0, 5):
        closes = [(u, i) for i, (inc, _) in enumerate(words[u])
                  if inc and (i+1 == len(words[u]) or not words[u][i+1][0])]
        for x, y in pairwise(closes):
            assert root[x] == root[y]
            f = add(path[y], path[x], -1)
            n, rem = divmod(sum(v for (_, j), v in f.items() if j >= 0), 2)
            assert not rem and n > 0
            assert not reduce(add(f, CUT["ROUND"], -n), basis)
            match = words[u][x[1]] == words[u][y[1]]
            same_payer += match
            if width(words, x) == width(words, y):
                same += 1
                both += match
            else:
                changed += 1
    return same, changed, same_payer, both


def main():
    source = json.loads(decompress((LAB["LOOPS"] / "source.json.gz").read_bytes()))
    a, b = LAB["SOURCE"]["A"], LAB["SOURCE"]["B"]
    trials = json.loads(decompress((HERE / "books.json.gz").read_bytes()))
    survey = json.loads(decompress((HERE / "survey.json.gz").read_bytes()))
    for priority, cases in enumerate(trials):
        w, start = LAB["decode"](source[a], cases[a]["to0"], "to0", priority)
        assert test(w, LAB["links"](w, start, source[a]["sink"])[2], False) == (65, 38, 30, 15)
        case = survey["reversed" if priority else "split"]
        w, start = LAB["decode"](source[b], case, "split", priority)
        assert test(w, LAB["links"](w, start, source[b]["sink"])[2], True) == (62, 40, 36, 16)
    print("66 with the same last payer. Of these 31 also have the same width.")
    print("127 equal-width intervals. All 205 fixed for nonnegative handling surcharges.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
