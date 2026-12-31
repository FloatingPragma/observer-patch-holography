"""Bounds on the number of receipts in a repeating clock pattern."""

from collections import Counter, defaultdict, deque
from pathlib import Path
from runpy import run_path


LAB = run_path(str(Path(__file__).with_name("circuit.py")))
A, B, C = LAB["A"], LAB["B"], LAB["C"]
U, V = (-1, 1), (0, 1)


def contacts(books):
    """Credit before an issue and credit on receipt, matched by directed ordinal."""
    sent, received = {}, {}
    for x, word in books.items():
        counts = Counter()
        credit = 0
        for op in word:
            y = LAB["LAB"]["step"](x, op % 3)
            counts[op] += 1
            if op < 3:
                sent[x, y, counts[op]] = credit
            else:
                credit += 1
                received[y, x, counts[op]] = credit
    legs = defaultdict(list)
    assert all(x not in books or (x, y, k) in sent for x, y, k in received)
    assert all(y not in books or (x, y, k) in received for x, y, k in sent)
    for (x, y, k), c in sent.items():
        if y in books and c:
            legs[x, y].append((c, received[x, y, k]))
    return legs


def shorter(legs, p):
    """Both strict orders of the two periods forbid this number p of ticks."""
    inside = set()
    for (x, y), forward in legs.items():
        for a, b in forward:
            for c, d in legs.get((y, x), ()):
                if c > b and (c-b)//p >= (d-a+p-1)//p:
                    assert d > a
                    if (y, x) in inside:
                        return True
                    inside.add((x, y))
    return False


def dates(books, legs, marks, p):
    """Find integer dates of equal periods using only comparisons in the panel."""
    n = len(books)*p
    first = {x: j*p for j, x in enumerate(books)}
    graph = [{} for _ in range(n)]

    def require(x, i, y, j):
        k, r = divmod(i-1, p)
        m, s = divmod(j-1, p)
        out = graph[first[x]+r]
        target = first[y]+s
        weight = 1+n*(k-m)
        if target not in out or out[target] < weight:
            out[target] = weight

    for x in books:
        for i in range(1, p+1):
            require(x, i, x, i+1)
    for (x, y), span in legs.items():
        for i, j in span:
            require(x, i, y, j)
    for pair in marks:
        for k, (x, _, seq) in enumerate(pair):
            for i, j in enumerate(seq, 1):
                if j:
                    require(pair[1-k][0], j, x, i)

    todo = deque(range(n))
    queued = set(todo)
    when = [0]*n
    length = [0]*n
    while todo:
        a = todo.popleft()
        queued.remove(a)
        for b, step in graph[a].items():
            if when[b] >= when[a]+step:
                continue
            when[b] = when[a]+step
            length[b] = length[a]+1
            if length[b] >= n:
                raise ValueError('incompatible dates')
            if b not in queued:
                todo.append(b)
                queued.add(b)
    assert all(when[a]+step <= when[b] for a, row in enumerate(graph)
               for b, step in row.items())
    return {x: when[i:i+p] for x, i in first.items()}


def predicted(word):
    return 3 if word in (0, 15) else 6 if word in (5, 10) else 12


def check():
    stats = Counter()
    for (level, rot, desc, j, q), books, marks in LAB["records"](True):
        assert (rot, desc, j) == (1, True, 4)
        assert len(books) == 85
        legs = contacts(books)
        if q == 1:
            assert {(4, 3), (14, 13)} <= set(legs[V, U])
            assert (6, 5) in legs[U, V]
        if level == 5:
            assert all(shorter(legs, i) for i in range(1, 13))
            stats[level, "excluded through 12"] += 1
            continue
        assert level == 202
        p = predicted(q % 16)
        trio = {k: s for k, s in legs.items() if set(k) <= {B, U, V}}
        assert all(shorter(trio, i) for i in range(1, p))
        two = {k: s for k, s in trio.items() if B not in k}
        if q % 16 == 15:
            dates({U: books[U], V: books[V]}, two, (), 1)
        else:
            assert all(shorter(two, i) for i in range(1, p))
        dates(books, legs, marks, p)
        stats[level, p] += 1
    return stats


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    for key, n in check().items():
        print(key, n)
