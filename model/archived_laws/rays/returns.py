"""A return to the first question. Only the reader's public words enter the counts."""
from collections import Counter
from itertools import islice
import json
from math import asin, pi, sqrt

from . import law
from .run import calibration
from .screen import screens


def signs(log, lookup):
    first, middle, last = law.keys
    assert [set(page) for _, page in log] == [{first, last}, {middle}]
    words = law.read(log)
    result = []
    for k, q in zip(law.keys, (0, 1, 0), strict=True):
        left, right = words[k]
        assert left == right
        port, sign = lookup[left]
        assert port == q
        result.append(sign)
    return tuple(result)


def panel(board, receiver, n):
    lookup = calibration()
    counts = []
    for mode in ("live", "single", "reuse"):
        triples = Counter()
        for index in range(n):
            _, logs = law.run(board, index, (0, 1, 0), mode)
            x, y, z = signs(logs[receiver], lookup)
            triples["".join("+" if t == 1 else "-" for t in (x, y, z))] += 1
        returned = sum(c for t, c in triples.items() if t[0] == t[2])
        adjacent = sum(c for t, c in triples.items() if t[0] == t[1])
        if mode == "reuse":
            assert returned == n
        counts.append(dict(mode=mode, same_endpoints=returned, same_first_two=adjacent,
                           triples=dict(sorted(triples.items()))))
    return dict(observer=receiver, samples=n, counts=counts)


def main():
    if not __debug__:
        raise RuntimeError("The return test requires assertions")
    small, fine = islice(screens(), 2)
    c = 2 * asin(1 / sqrt(5)) / pi
    predicted = dict(live=0.6, single=(1 + c**2) / 2, reuse=1)
    print(json.dumps(dict(predicted=predicted,
                          trials=[panel(small, 9, 1024), panel(fine, 36, 64)]), indent=2))


if __name__ == "__main__":
    main()
