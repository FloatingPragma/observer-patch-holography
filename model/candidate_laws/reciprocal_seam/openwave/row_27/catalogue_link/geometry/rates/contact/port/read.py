"""One shared face. Test which records of two outside stations must agree."""

import argparse
from fractions import Fraction as Q
import json
from pathlib import Path
from itertools import combinations

from .. import read as clock

HERE = Path(__file__).resolve().parent
pump = clock.pump
BASE = pump.BASE


def chart(full):
    src = pump.run(full)
    assert src == json.loads((pump.HERE / "readings.json").read_bytes())
    assert src["manifest_sha256"] == clock.s.R.PIN
    enc = json.loads((pump.ledger.HERE / "readings.json").read_bytes())["cut"]
    owners = set(enc["owners"])
    assert len(owners) == 15 and enc["internal_contacts"] == 17
    p, C, A = pump.chart()
    inside = []
    outside = []
    for j, t in enumerate(p["taps"]):
        assert (t[0] in owners) == (t[3] in owners)
        (inside if t[0] in owners else outside).append(j)
    assert len(inside) == 16
    assert all(min(p["left"][k], p["right"][k]) >= 0 for k in inside)
    # Verify the undriven internal bridge explicitly.
    gradients, _ = pump.ledger.held.gradients()
    missing = {tuple(sorted(e)) for e, x in gradients.items() if x} - {
        tuple(sorted(t[:4:3])) for t in p["taps"]
    }
    assert missing == {(BASE + 1242, BASE + 1243)}

    def support(indices):
        return {f for i in indices for f in range(C.cols) if C[i, f]}

    assert support(inside) == {0, 1, 2, 3} and support(inside) & support(outside) == {2}
    assert A[2, 2] == 19 and p["ids"][2] == 77339
    g, c = C[inside, 2], C[outside, 2]
    assert (g.dot(g), c.dot(c)) == (14, 48)
    assert C[outside, :] * A.inv() * C[inside, :].T == c * g.T / 19
    assert all(p["right"][i] >= 0 for i in outside if C[i, 2])
    # The interior and exterior circuit controls are supplied by the same launchers.
    assert all(src["circuits"][k]["inside"] == (k < 3) for k in (0, 2, 4))
    assert [src["circuits"][k]["face"] for k in (0, 2, 4)] == [
        p["ids"][i] for i in (0, 3, 8)
    ]
    return src, p, C, A, inside, outside


def slots(p, field):
    return tuple(
        x for i in clock.OBSERVERS for x in clock.s.vectors(p, field, BASE + i)
    )


def difference(a, b, i, j, n):
    return sum(a[k][i] * b[n - k][j] - a[k][j] * b[n - k][i] for k in range(n + 1))


def run(full=False):
    src, p, C, A, inside, outside = chart(full)

    def circuit(k):
        return list(map(int, C[:, k]))

    col = {k: circuit(k) for k in (0, 3, 8)}
    if full:
        clock.s.bridge.paths.r.collider([dict(**p, arms=list(col.values()))])
    c = [Q(C[j, 2]) if j in outside else Q() for j in range(C.rows)]
    next_y = slots(p, clock.s.bridge.step(p, c, [Q()] * C.cols)[0])
    assert slots(p, c) == (1, 0, -1) * 2 and next_y[1::3] == (Q(1, 12), Q(1, 18))

    # The first two fields vanish on every edge with an unknown second face.
    # Thus the third is exact on every edge and the fourth on all six slots.
    def flight(launch, horizon=4):
        rows = list(clock.rates.late.trace(p, launch, horizon))
        assert all(
            y == 0
            for v in rows[: horizon - 2]
            for y, r in zip(v, p["right"], strict=True)
            if r < 0
        )
        return [slots(p, v) for v in rows]

    a, b = [flight(col[k]) for k in (0, 3)]
    for count, rows in [(5, a), (4, b)]:
        eta = Q(count, 171)
        assert rows[1] == (eta, 0, -eta) * 2 and rows[2][1::3] == (eta / 12, eta / 18)
    # Pointwise minors may be nonzero. Agreement concerns convolution.
    assert all(
        difference(a[1:], b[1:], i, j, n) == 0
        for i, j in combinations(range(6), 2)
        for n in range(3)
    )
    assert all(row == 0 for row in a[0] + b[0])
    terms = [a[k][0] * b[4 - k][1] - a[k][1] * b[4 - k][0] for k in range(1, 4)]
    assert all(terms) and sum(terms) == 0
    point = a[3][0] * b[3][1] - a[3][1] * b[3][0]
    assert point != 0
    # Each receiver could be read one count late. A fixed delay on both
    # histories preserves the null. A one-arm delay need not.
    delayed = [(*v[:3], *b[max(i - 1, 0)][3:]) for i, v in enumerate(b)]
    missed = difference(a, delayed, 0, 3, 2)
    assert missed == -Q(20, 171**2)
    # A second channel at the exterior defeats the first-slot prediction.
    bypass = flight([x + y for x, y in zip(col[3], col[8], strict=True)], horizon=3)
    leak = difference(a, bypass, 0, 3, 2)
    assert leak == Q(95, 171**2)
    return dict(
        release=src["release"],
        run=src["run"],
        manifest_sha256=src["manifest_sha256"],
        shared=p["ids"][2],
        weight=str(A[2, 2]),
        inside=14,
        outside=48,
        owners=[BASE + i for i in clock.OBSERVERS],
        next_middle=list(map(str, next_y[1::3])),
        circuits=[
            dict(face=p["ids"][f], slots=[list(map(str, row)) for row in rows])
            for f, rows in [(0, a), (3, b)]
        ],
        nonzero_pointwise_minor=str(point),
        cancelled_terms=list(map(str, terms)),
        convolution_minors_after_arrival=45,
        delayed_slot=str(missed),
        outside_bypass=str(leak),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--verify", action="store_true")
    opts = parser.parse_args()
    result = run(opts.full)
    if opts.verify:
        assert result == json.loads((HERE / "readings.json").read_bytes())
        print("Verified the single face, two exterior records and controls.")
    else:
        print(json.dumps(result, indent=2))
