"""Moving charged cores on the deposited seven-visit path. Exact bounds."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

from . import neutral_reach as n

OUT = Path(__file__).with_suffix(".json")
RATE = (Q(".785398"), Q(".785399"))
MENU = (14, 21, 17, 16, 9, 13, 10)
CAP = {3: Q(".832"), 4: Q(".726")}


def positive(diag, adjacent):
    """All leading determinants of a symmetric tridiagonal are positive."""
    u, v = 1, diag[0]
    assert v > 0
    for a, b in zip(diag[1:], adjacent, strict=True):
        u, v = v, a * v - b * b * u
        assert v > 0


def blocks(order, r):
    # A triple is on the left, with room for a separator and a quartet.
    # Either quartet can use the whole guide in the upper bound.
    last = len(order) + 1 - r
    end = last - 5 if r == 3 else last
    start = direction = 0
    for j in range(end + 1):
        z = order[j : j + r]
        new = 0
        if j != end:
            new = int(z == sorted(z)) - int(z == sorted(z, reverse=True))
        if new:
            # Adjacent windows share at least two distinct entries.
            assert not direction or direction == new
            direction = new
        else:
            # Place the shift on the upper diagonal, transposing if needed.
            a = Q(".708")
            yield tuple(a if k in (0, last) else a * a for k in range(start, j + 1))
            start, direction = j + 1, 0


def certify(slots, r):
    shift = Q(".354") if r == 3 else Q(1, 4)
    seen, rows = set(), []
    for offset in range(7):
        order = [(s - 1 - offset) % 7 for s in slots]
        parts = list(blocks(order, r))
        assert sum(map(len, parts)) == (449 if r == 3 else 453)
        rows.append([sum(len(d) - 1 for d in parts), max(map(len, parts))])
        for d in set(parts) - seen:
            # CAP² I - MᵀM. No singular-value rounding.
            positive(
                [CAP[r] ** 2 - x * x - (shift**2 if j else 0) for j, x in enumerate(d)],
                [shift * x for x in d[:-1]],
            )
            seen.add(d)
    return rows


def quartet(slots, menu):
    """Uniform price floor on all lower locations, including interference."""
    floor = Q(".55") if menu == MENU else Q(".4668")
    w = [Q(menu[t - 1], sum(menu)) for t in slots]
    for start in range(453):
        sides = (w[start - 1] if start else 0) + (w[start + 3] if start < 452 else 0)
        a = w[start : start + 3]
        diag = [
            Q(field, 108)
            - floor
            + RATE[0]
            * (sides + sum(x * (1 if k in (j, j + 1) else 2) for j, x in enumerate(a)))
            for k, field in enumerate((14, 6, 6, 14))
        ]
        positive(diag, [RATE[0] * x for x in a])
    return floor


def wide(slots):
    """One uniform quartet in each end ten, upper in the left or right ten."""
    w = [Q(MENU[t - 1], 100) for t in slots]
    result = []
    for upper in (0, 1):
        exchange = Q(0)
        for j, start, edge in [(0, 0, 9), (1, 446, 445)]:
            exchange += Q(12, 90) * sum(w[start : start + 9])
            exchange += Q(4 + (upper == j), 10) * w[edge]
        result.append(Q(44, 108) + RATE[1] * exchange)
    return result


def report():
    holders, schedule = n.chart()
    slots = list(map(int, schedule))
    assert len(holders) == 456 and sum(MENU) == 100
    assert all(a != b for a, b in zip(slots, slots[1:]))
    return dict(
        manifest=json.loads(n.f.OUT.read_bytes())["manifest"],
        inputs={
            p.name: sha256(p.read_bytes()).hexdigest()
            for p in (n.f.OUT, n.OUT, n.OUT.with_name("free_return.json"))
        },
        holders=[holders[i] for i in (0, 9, 446, 455)],
        windows={str(r): certify(slots, r) for r in CAP},
        limits={str(r): str(CAP[r]) for r in CAP},
        menu=MENU,
        tight_floor=[str(2 * quartet(slots, m)) for m in (MENU, (1,) * 7)],
        wide_upper=list(map(str, wide(slots))),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
