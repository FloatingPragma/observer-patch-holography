"""Which independent scalar standards qualify a completely ungrouped nine-outlet meter?"""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
C, N, T, M, Z, P, W, Y = BASE["CREW"]
OUT = BASE["OUT"]
EXTRA = (P, Y)
PAID_DOORS = {M: 33358348, W: 32670726, Y: 32674305}


def rank(rows):
    rows = [[F(x) for x in row] for row in rows]
    k = 0
    for j in range(len(rows[0])):
        candidate = next((i for i in range(k, len(rows)) if rows[i][j]), None)
        if candidate is None:
            continue
        rows[candidate], rows[k] = rows[k], rows[candidate]
        pivot = rows[k][j]
        rows[k] = [x / pivot for x in rows[k]]
        for i in range(k + 1, len(rows)):
            amount = rows[i][j]
            rows[i] = [a - amount * b for a, b in zip(rows[i], rows[k])]
        k += 1
    return k


def value(row, gains):
    return sum(c * g for c, g in zip(row, gains, strict=True))


def main():
    columns, booked = BASE["standards"]()
    counts, _ = BASE["S"]["certify"]()
    h = {u: [F(c[v], 2466) for v in OUT] for u, c in counts.items()}
    g = [booked.get(v, 0) for v in OUT]
    anchors = (T, Z, C, N)
    # The six actually purchased 822-input columns for the enrolled standards
    # certify this rank independently of the remaining two calculated rows.
    for u in (*anchors, *EXTRA):
        assert all(h[u][i] == F(columns[u][v], 822) for i, v in enumerate(OUT))
    basic = [h[u] for u in anchors]
    complete = basic + [h[u] for u in EXTRA]
    assert rank(basic) == 4 and rank(complete) == rank(list(h.values())) == 6
    assert [value(row, g) for row in complete] == [1, 1, 0, 0, -1, -3]

    # Two independently checked zero combinations suffice for the complete
    # stock response, even if the nine payees have unrelated real gains.
    shared = [int(v == 33363974) for v in OUT]
    ends = [int(v in (32670726, 32676864)) for v in OUT]
    grounded = basic + [ends, shared]
    assert value(ends, g) == value(shared, g) == 0
    assert rank(grounded) == rank(grounded + list(h.values())) == 6
    assert rank(grounded[:-1]) == rank(basic + [shared]) == 5
    assert all(value(h[u], g).denominator == 1 for u in BASE["CREW"])
    half = [-2, 1, F(-5, 2), 3, -3, -3, 0, 1, 2]
    assert [value(row, half) for row in complete] == [1, 1, 0, 0, F(1, 2), F(1, 2)]
    # A paid turn followed by putting the outgoing deposit into custody
    # leaves the working stock fixed. Its working response is h(u)-g(v).
    with gzip.open(HERE.parent / "receipts.json.gz") as stream:
        cases = json.load(stream)
    for u, v in PAID_DOORS.items():
        row = [x - int(out == v) for x, out in zip(h[u], OUT, strict=True)]
        complete.append(row)
        altered = g.copy()
        sides = [dest for dest in BASE["G"]["PEERS"](u) if dest in OUT]
        assert len(sides) == 2 and v in sides
        sibling = next(dest for dest in sides if dest != v)
        altered[OUT.index(v)] += F(1, 2)
        altered[OUT.index(sibling)] -= F(1, 2)
        assert all(value(h[worker], altered) == value(h[worker], g) for worker in h)
        assert value(row, altered) == value(row, g) - F(1, 2)
        for sample in cases.values():
            doors, payers = sample["graph"][str(u)][0], sample["graph"][str(v)][1]
            paid = sample["arms"]["held"]["books"]
            out_count = bytes.fromhex(paid[str(u)]).count(doors.index(v))
            in_count = bytes.fromhex(paid[str(v)]).count(3 + payers.index(u))
            assert out_count == in_count > 0
        print(
            "Departed hand",
            u,
            "after payment to",
            v,
            ":",
            value(row, g),
            "or",
            value(row, altered),
        )
    assert rank(complete) == 9
    print(
        "Independent scalar calibration ranks: 4 existing, 6 for all stock, 9 with hands."
    )


if __name__ == "__main__":
    assert __debug__
    main()
