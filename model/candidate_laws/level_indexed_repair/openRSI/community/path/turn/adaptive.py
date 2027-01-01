"""Choose a later comparison from earlier replies. Check exact decision depths."""

from functools import lru_cache
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

M = run_path(str(Path(__file__).with_name("marker.py")))
C = M["C"]
BASE = (1, 0, 1, 0, 0, 1, 0, 0)
rot = [(BASE[k:] + BASE[:k]) * 6 for k in range(8)]


def sign(x, k):
    return sum(x[k : k + 4]) - 1


def ask(read):
    a, b = read(0), read(6)
    return a, b, read(13 if a == b else 11)


DECODE = {ask(lambda j: sign(x, j)): k for k, x in enumerate(rot)}


def sums(i, j):
    return tuple(sign(rot[i], k) + sign(rot[j], k) for k in range(4))


def possibilities(free):
    for a, b in product(range(8), repeat=2):
        for r in range(8 if free else 1):
            yield sums(a, b) + sums((a + 1 + r) % 8, (b + r) % 8), (a - b) % 8


def short(marks, x):
    """Four fixed sums and at most one selected later sum."""

    def get(start, k):
        j = start + 9 * k
        return marks[j + 4] - marks[j] - 6

    values = tuple(get(x, k) for k in range(4))
    if values == (1, 1, 1, 1):
        return 4
    ((a, b),) = [(i, j) for i in range(8) for j in range(i, 8) if sums(i, j) == values]
    if a == b:
        return 0
    left, right = sums((a + 1) % 8, b), sums((b + 1) % 8, a)
    k = next(i for i in range(3) if left[i] != right[i])
    later = get(x + 64, k)
    assert later in (left[k], right[k])
    return (a - b if left[k] == later else b - a) % 8


class Questions:
    """A bit marks a possible case. Actions 0..3 are before the change, 4..7 after."""

    def __init__(self, rows):
        data = sorted(set(rows))
        self.all = (1 << len(data)) - 1
        self.labels = [
            sum(1 << i for i, (_, d) in enumerate(data) if d == v) for v in range(8)
        ]
        self.cuts = [
            [
                sum(1 << i for i, (x, _) in enumerate(data) if x[q] == v)
                for v in range(3)
            ]
            for q in range(len(data[0][0]))
        ]

    def known(self, mask):
        return next((i for i, g in enumerate(self.labels) if mask & g == mask), None)

    @lru_cache(None)
    def best(self, mask, start):
        if self.known(mask) is not None:
            return 0, -1
        candidates = [(99, -1)]
        for q in range(start, len(self.cuts)):
            parts = [mask & g for g in self.cuts[q] if mask & g]
            if len(parts) > 1:
                candidates.append(
                    (1 + max(self.best(p, 4 * (q // 4))[0] for p in parts), q)
                )
        return min(candidates)

    def fixed(self, questions):
        masks = [self.all]
        for q in questions:
            masks = [m & g for m in masks for g in self.cuts[q] if m & g]
        return all(self.known(m) is not None for m in masks)

    def minimum(self):
        for n in range(1, 9):
            if any(self.fixed(qs) for qs in combinations(range(len(self.cuts)), n)):
                return n
        raise AssertionError("No fixed reader")

    def read(self, marks, x, y):
        mask, start = self.all, 0
        visits = [0, 0]
        while self.known(mask) is None:
            _, q = self.best(mask, start)
            assert q >= start
            block, k = divmod(q, 4)
            j = (x, y)[block] + 8 * visits[block] + k
            value = marks[j + 4] - marks[j] - 6
            assert value in (0, 1, 2)
            visits[block] += 1
            mask &= self.cuts[q][value]
            assert mask and max(visits) <= 4
            start = 4 * block
        return self.known(mask), sum(visits)


def test():
    assert len(DECODE) == 8
    assert (
        max(
            len({tuple(sign(w, k) for k in qs) for w in rot})
            for qs in combinations(range(8), 3)
        )
        == 6
    )
    distance = Questions(
        (sums(a, b), min((a - b) % 8, (b - a) % 8))
        for a, b in product(range(8), repeat=2)
    )
    together, free = (Questions(possibilities(r)) for r in (False, True))
    for reader, pair in zip(
        (distance, together, free), [(4, 4), (5, 6), (7, 7)], strict=True
    ):
        assert (reader.best(reader.all, 0)[0], reader.minimum()) == pair
    assert together.fixed((0, 1, 2, 3, 4, 6))
    assert free.fixed((0, 1, 2, 3, 4, 5, 6))

    counts = [0, 0, 0]
    history = set()
    for lab, row, d, arm in M["records"]():
        marks = C["buyer"](lab, row, 0, 120)[0][:121]
        first = C["buyer"](lab, row, 1, 40)[1]
        for x in range(16, 24):
            a, b = (DECODE[ask(lambda k: sign(w, x - 1 + k))] for w in first)
            history.add((a, b))
            assert (a - b) % 8 == d % 8
            assert together.read(marks, x, x + 64)[0] == short(marks, x) == d % 8
            counts[0] += 1
            for y in range(80, 88):
                assert free.read(marks, x, y)[0] == d % 8
                counts[1] += 1
            # Predict both later words from H's six signs and the operation.
            delta = (1, 3) if arm == "outer" else (2, 0)
            forecast = [
                rot[(k + r) % 8][:32] for k, r in zip((a, b), delta, strict=True)
            ]
            for i, pred in enumerate(forecast):
                start = x + 128 - 1
                at_h = C["buyer"](lab, row, 1, 190)[1][i]
                at_arm = M["S"]["local"](lab, row, 6 + 2 * i, 190)[0]
                assert pred == at_h[start : start + 32] == at_arm[start : start + 32]
                counts[2] += 32
    assert counts == [512, 4096, 32768] and len(history) == 64
    print(
        "Adaptive/fixed depths 4/4, 5/6, 7/7. Matched and independent starts, held replies:",
        counts,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    test()
