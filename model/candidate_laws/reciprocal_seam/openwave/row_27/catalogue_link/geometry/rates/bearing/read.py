"""At the first changed count compare two recovered directions on the same display."""

import argparse
from fractions import Fraction as Q
import json
from math import exp
from pathlib import Path
from struct import Struct

from sympy import Matrix, eye

from model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.recovery.ports.cover import (
    read as cover,
)
from ..contact.port import read as port

clock = port.clock
HERE = Path(__file__).resolve().parent
SITES = (275498, 275436)
LABELS = [10, 3, 1]
ANCHOR = 6


def sample():
    pr = port.pump.r.price
    root = pr.send.m.ARCHIVE / pr.send.m.RUN / "material"

    def read(i, name):
        fmt = Struct(pr.stock.FORMATS[name])
        with (root / name).open("rb") as f:
            f.seek(i * fmt.size)
            return fmt.unpack(f.read(fmt.size))

    return [
        dict(
            index=i,
            key=read(i, "keys.u64")[0],
            ports=list(read(i, "ports.u8")),
            row=bytes(read(i, "rows.u8")).hex(),
        )
        for i in SITES
    ]


def axes(M, n):
    u = M[10, :] - M[1, :]
    v = M[3, :] - M[1, :]
    w = M[ANCHOR, :]
    frame = u.col_join(v).col_join(w)
    # Orthonormal combinations of four rows. Avoid irrational entries
    # by working directly with the Gram matrix.
    G = u.T * u / 2 + (2 * v - u).T * (2 * v - u) / 6 + w.T * w

    def positive(H):
        return all(H[:i, :i].det() > 0 for i in (1, 2, 3))

    assert positive(n * G - 170 * eye(3)) and not positive(n * G - 171 * eye(3))
    assert positive(600 * eye(3) - n * G)
    assert frame.det() < 0
    return frame


def response(p, C, A):
    # Finite known columns only. At comparison one even the edges with
    # a missing second face are exact. Bound their feedback at count three.
    K = C * A.inv() * C.T
    J = [i for i, r in enumerate(p["right"]) if r < 0]
    start = C[:, 8]
    assert not any(start[J, :])
    y = list(clock.rates.late.trace(p, list(map(int, start)), 4))
    assert Matrix(y[1]) == start - K * start / 9
    assert (
        Matrix(y[3])
        == start - 6 * K * start / 9 + 5 * K**2 * start / 81 - K**3 * start / 729
    )
    peak = max(abs(y[1][j]) for j in J)
    assert peak == Q(1, 9)
    err = [6 * peak * sum(abs(Q(K[i, j])) for j in J) / 81 for i in range(C.rows)]
    return port.slots(p, y[3]), [abs(x) for x in port.slots(p, err)]


def box(row, deltas):
    return [(x - w, x + w) for x, w in zip(row, deltas, strict=True)]


def evaluate(row, deltas, frame, eta):
    # The blank and occupied signed stock currents add opposite amounts
    # on slots zero and two. Widen for both before bounding display norms.
    middle = row[1]
    assert abs(middle) > deltas[1]
    handed = 1 if middle > 0 else -1
    lo, hi = abs(middle) - deltas[1], abs(middle) + deltas[1]
    bound = Q(1, 171) * Q(5, 10**8)
    both = box(row, [deltas[0] + bound, deltas[1], deltas[2] + bound])

    def limits(a, b):
        return 0 if a <= 0 <= b else min(a * a, b * b), max(a * a, b * b)

    norms = list(zip(*(limits(a, b) for a, b in both), strict=True))
    # Singular bounds of the empirical map on the zero-sum plane.
    square_min, square_max = sum(norms[0]), sum(norms[1])
    low = Q(170, 600) * lo * eta[0] * Q(1732, 1000) / square_max
    high = Q(600, 170) * hi * eta[1] * Q(1733, 1000) / square_min
    assert low > 0 and high < 1 and 2 * 600 * eta[1] ** 2 < 170 * square_min

    def pairs(x):
        return [str(v) for v in x]

    signed = sorted((-handed * lo * eta[0], -handed * hi * eta[1]))
    triple = sorted([t * Q(frame.det()) for t in signed])
    return dict(
        truncated=pairs(row),
        error=pairs(deltas),
        middle=pairs(both[1]),
        normalized_determinant=pairs(signed),
        triple=list(map(float, triple)),
        display_sine_abs=list(map(float, (low, high))),
    )


def pickup(p, C, A):
    K = C * A.inv() * C.T
    mark = C[:, 8]
    unit = C[:, 8] * 0
    unit[7] = 1
    assert unit.dot(mark) == 0
    paths = list(clock.rates.late.trace(p, list(map(int, unit)), 4))
    output = []
    for owner, helper, peer in ((1374, 1362, 1375), (1312, 1360, 1315)):
        local = {}
        for j, t in enumerate(p["taps"]):
            for a, b in ((0, 3), (3, 0)):
                if t[a] == owner + port.BASE:
                    local[t[a + 1]] = (t[b] - port.BASE, j)
        assert helper in (local[0][0], local[2][0])
        assert local[1][0] == peer
        term = port.pump.r.swap_term(4, 1)
        assert (term.left, term.right, term.flux) == (1, 4, 1)
        j = local[1][1]
        # A one-count impulse at contact seven misses the middle slot.
        assert K[j, 7] == 0 and K[j, j] <= Q(5, 4)
        # The first three step response coefficients are exact here.
        assert all(
            y == 0
            for v in paths[:2]
            for y, r in zip(v, p["right"], strict=True)
            if r < 0
        )
        t2, t3 = (abs(v[j]) for v in paths[2:])
        lower = 1 - Q(12, 5832) - (t2 + t3) / 54
        assert lower > Q(997, 1000)
        output.append(
            dict(
                helper=helper,
                peer=peer,
                tap=j,
                contact_response_abs=list(map(str, (t2, t3))),
                visibility_lower=str(lower),
            )
        )
    return output


def run(full=False):
    data = clock.run(full)
    assert data == json.loads((clock.HERE / "readings.json").read_bytes())
    h, meta = cover.load()
    assert meta["manifest_sha256"] == data["manifest_sha256"]
    M, n = cover.sample(h[30] + h[31])
    frame = axes(M, n)
    failure = (160 / 36) ** 18 * exp(-(160 - 36) / 2)
    panel_signs = []
    for c in (30, 31):
        x, _ = cover.sample(h[c])
        d = (x[10, :] - x[1, :]).col_join(x[3, :] - x[1, :]).col_join(x[6, :]).det()
        assert d < 0
        panel_signs.append(float(d))
    p, C, A = port.pump.chart()
    stations = json.loads((HERE / "stations.json").read_bytes())
    if full:
        assert sample() == stations
    for z, who, code in zip(stations, clock.OBSERVERS, (2, 8), strict=True):
        assert z["key"] == port.BASE + who
        row = bytes.fromhex(z["row"])
        assert row[22] == code and row[24] == 255 and row[47] == 1
        table = sorted(
            (t[j + 1], t[j + 2]) for t in p["taps"] for j in (0, 3) if t[j] == z["key"]
        )
        assert table == list(enumerate(LABELS)) and z["ports"] == LABELS
    direct, err = response(p, C, A)
    probes = pickup(p, C, A)
    source = data["ages"][0]
    for key in ("blank_write", "occupied_write"):
        assert max(map(abs, source[key])) < 5e-8
    eta = Q(1855, 10**13), Q(1869, 10**13)
    a, b = source["exterior_component"]
    assert float(eta[0]) < a < b < float(eta[1])
    results = [evaluate(direct[j : j + 3], err[j : j + 3], frame, eta) for j in (0, 3)]
    assert results[0]["triple"][0] > 0 > results[1]["triple"][1]
    return dict(
        **meta,
        run=data["run"],
        ports=LABELS,
        anchor=ANCHOR,
        per_panel=panel_signs,
        determinant=float(frame.det()),
        n=n,
        squared_error_threshold=160,
        failure_upper=failure,
        stations=[
            dict(owner=k["key"], pickup=probe, **v)
            for k, v, probe in zip(stations, results, probes, strict=True)
        ],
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
        print(
            "Verified the two directional signs, port calibration and unknown-face bounds."
        )
    else:
        print(json.dumps(result, indent=2))
