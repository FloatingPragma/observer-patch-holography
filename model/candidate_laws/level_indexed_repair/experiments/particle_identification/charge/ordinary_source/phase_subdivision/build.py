"""Rebuild the 20,400 home digits using the original chart and F3 elimination."""

from pathlib import Path
import gzip
from runpy import run_path

HERE = Path(__file__).resolve().parent
READER = run_path(str(HERE / "read.py"))


def main():
    q, near = READER["chart"]()
    order = [0]
    index = {0: 0}
    for u in order:
        for v in near[u]:
            if v not in index:
                index[v] = len(order)
                order.append(v)
    assert len(index) == len(q)
    # Artificial columns N, N+1 hold +1, -1. The extra two rows require
    # their sum zero and the additive correction to vanish at the donor.
    n = len(q)
    equations = []
    for u in order:
        row = [index[v] for v in near[u]]
        target = -(3 * q[u] + sum(q[v] for v in near[u])) // 3 % 3
        if target:
            row.append(n + 1 if target == 1 else n)
        equations.append(row)
    equations.extend(([n, n + 1], [index[0]]))
    pivots = READER["LOCAL"]["METER"]["eliminate"](equations)
    assert set(pivots) == set(range(n + 1))
    one, two = 0, 1 << (n + 1)
    for i, (plus, minus) in sorted(pivots.items(), reverse=True):
        pos, neg = one >> i, two >> i
        dot = (
            (pos & plus).bit_count()
            + (neg & minus).bit_count()
            - (neg & plus).bit_count()
            - (pos & minus).bit_count()
        )
        value = -dot % 3
        if value == 1:
            one |= 1 << i
        elif value == 2:
            two |= 1 << i
    correction = {u: ((one >> i) & 1) + 2 * ((two >> i) & 1) for u, i in index.items()}
    digits = bytes(q[u] + 3 * correction[u] for u in sorted(q))
    assert gzip.decompress((HERE / "ninths.gz").read_bytes()) == digits
    print("Rebuilt all", len(digits), "digits from the contact chart")


if __name__ == "__main__":
    assert __debug__
    main()
