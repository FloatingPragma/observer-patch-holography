"""Recover the prior credits delivered by each stop from the signed payments."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "challenge.py"))
T = C["T"]


def mark(w, r):
    from functools import cache

    @cache
    def positions(u, inc, v):
        return [j for j, item in enumerate(w[u]) if item == (inc, v)]

    def one(target, n, other):
        hits = [j for j, (inc, _) in enumerate(w[target]) if inc]
        start = r["start"][str(target)][0]
        assert min(n) > start and max(n) <= start + len(hits)
        seen = {}
        answer = []
        # The past of each longer prefix contains that of every earlier one.
        # At each source, a single maximal signed entry describes the prefix.
        for credit in n:
            todo = [(target, hits[credit - start - 1])]
            for u, last in todo:
                prev = seen.get(u, -1)
                if prev >= last:
                    continue
                seen[u] = last
                if u == other:
                    continue
                for j in range(last, prev, -1):
                    inc, v = w[u][j]
                    if inc:
                        i = positions(u, 1, v).index(j)
                        pos = positions(v, 0, u)[i]
                        if pos > seen.get(v, -1):
                            todo.append((v, pos))
            advance = sum(x for x, _ in w[other][: seen[other] + 1])
            assert advance > 0
            answer.append(r["start"][str(other)][0] + advance)
        return tuple(answer)

    return one(170, [32], 131)[0], one(131, [35, 37, 44], 170)


def run(size, stream):
    counts = Counter()
    for key, w, r, pair in stream:
        a, b = mark(w, r)
        assert C["P"]["marked"](w, r, 131, 170)[5][0] > 44
        assert C["P"]["marked"](w, r, 170, 135)[7][0] > 32
        if size >= 6:
            assert a == pair["170"][32 - 17]
            assert b == tuple(pair["131"][i - 24] for i in (35, 37, 44))
        truth = {44, 50, 71} <= set(map(int, key[2:].split("-")))
        counts[truth, a == 39, b == (22, 25, 32)] += 1
    assert sum(counts.values()) == {2: 198, 3: 660, 4: 1485, 5: 321, 6: 24, 7: 24}[size]
    assert all(short == a == b for short, a, b in counts)
    print(size, counts, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run(7, C["trials"](7))
    run(6, C["trials"]())
    for size in (5, 4, 3, 2):
        run(size, T["trials"](size))
