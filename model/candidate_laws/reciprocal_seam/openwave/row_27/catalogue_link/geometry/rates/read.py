"""A two-contact coherence separates a secular rate from a compact oscillation."""

import argparse
from cmath import exp, phase
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import sqrt
from pathlib import Path

from sympy import Matrix

from . import window
from ..survey.late import read as late

HERE = Path(__file__).resolve().parent
r = late.r
s = late.s
ROUTES = {1: [[0], [7]], -5: [[2, 1, 4, 5, 3], [8, 6, 9, 11, 10]]}
DEPTH = 12


def mode(n):
    # sin(n theta)/sin(theta), cos(n theta)
    x, y = Q(0), Q(1)
    for _ in range(n):
        x, y = y, 4 * y / 3 - x
    return x, y - 2 * x / 3


def relative(n, route, carrier, scalar, transfer, loops):
    y, _ = mode(n)
    return (
        -(
            (carrier + transfer) * n
            + (scalar * route**2 + route * (2 * loops - transfer)) * y
        )
        / 108
    )


def bins(n, route, phi):
    _, cs = mode(n)
    g = exp(-(route**2) * float(1 - cs) / (108 * sqrt(5)) + 1j * float(phi))
    return [round(0.5 + v / 4, 12) for v in (g.real, g.imag)]


def angle(read):
    a, b = read
    g = complex(4 * a - 2, 4 * b - 2)
    if abs(g) < 0.8:
        raise ValueError("Unresolved coherent return")
    return phase(g)


def decode(one, two):
    return (3 * two - 4 * one) / 2


def signed_word(p, C, path, index, route, cols, ab):
    owners = {i for t in p["taps"] for i in t[:4:3]}
    start = {i: 1 if i in cols else 4 for i in owners}
    start.update({s.A: ab[0], s.B: ab[1]})
    end = start.copy()
    shift = [0] * len(C)
    for j in path + path[-2::-1]:
        x, y = p["taps"][j][:4:3]
        swap = s.swap_term(end[x], end[y])
        end[x], end[y] = swap.left, swap.right
        shift[j] += swap.flux
    edge = late.PAIR[index]
    i, j = p["taps"][edge][:4:3]
    sign = s.swap_term(start[i], start[j]).flux
    start[i], start[j] = start[j], start[i]
    assert start == end and abs(sign) == 1
    assert shift == [
        sign * (int(k == edge) - int(route == -5) * int(v))
        for k, v in enumerate(C[:, index])
    ]
    return sign


def preparation():
    db = json.loads((r.r.price.HERE / "sample.json").read_bytes())[1]
    ids, lo, hi, lap = r.r.price.chart(db, 5)
    for i, cols in enumerate(s.MATCHED):
        source = Matrix([int(k in cols) - 3 * int(k == s.A) for k in ids])
        u = lo * source
        assert u == hi * source
        z = Matrix.zeros(lap.rows - u.rows, 1)
        assert lap * u.col_join(z) == source.col_join(z)
        pot = dict(zip(ids, map(Q, u), strict=True))

        def diff(x, y):
            return pot[s.PREFIX + x] - pot[s.PREFIX + y]

        voltage = diff(1234, 1569) - diff(1573, 1594)
        scalar = Q(0 if i == 1 else 1, 3)
        carrier = 2 * voltage + 5 * scalar
        assert carrier == [-Q(2, 3), 0, 0][i]
        yield cols, voltage, scalar, carrier


def audit(paths, p, C, cols, route):
    for ab in ((6, 0), (4, 5), (5, 4)):
        a, b = [
            signed_word(p, C, path, i, route, cols, ab) for i, path in enumerate(paths)
        ]
        assert a == (-1 if cols == s.MATCHED[1] else 1) and b == -1
    return a


def run(full=False):
    raw = (late.HERE / "readings.json").read_bytes()
    source = late.run(full)
    assert source == json.loads(raw)
    p, _, _ = s.bridge.direction.prepare()
    C = s.bridge.paths.r.incidence(p)
    # Both closures are supported on the two complete rims.
    v = [int(i == 0) - int(i == 7) for i in range(len(C))]
    L = (C[:, 0] - C[:, 1]).tolist()
    rays = [C[:, j].tolist() for j in (0, 1, 3)]
    assert [sum(a * b for a, b in zip(L, u, strict=True)) for u in rays] == [6, -6, 0]
    assert L[6] == -1
    angular = {}
    for route, paths in ROUTES.items():
        diff = [Q(x) - int(route == -5) * y for x, y in zip(v, L, strict=True)]
        transverse = [Q(route * y, 6) for y in L]
        rest = [a - b for a, b in zip(diff, transverse, strict=True)]
        assert sum(x * x for x in rest) == Q(5, 3)
        assert sum(x * x for x in transverse) == Q(route**2, 3)
        assert not any(rest @ C)
        assert rest[6] == Q(1, 6)
        angular[str(route)] = [str(-Q(route * k, 54)) for k in (1, -1, 0)]
    trials = []
    for i, (cols, voltage, scalar, carrier) in enumerate(preparation()):
        routes = {}
        for route, paths in ROUTES.items():
            sign = audit(paths, p, C, cols, route)
            samples = {}
            for name, t, loops in (
                ("clear", 0, 0),
                ("transferred", 1, 0),
                ("negative_three", 0, -3),
            ):
                steps = [
                    relative(n, route, carrier, scalar, t, loops)
                    for n in range(DEPTH + 1)
                ]
                assert max(map(abs, steps)) < 1
                rate = decode(*steps[1:3])
                assert rate == -(carrier + t) / 108
                readings = [bins(n, route, z) for n, z in enumerate(steps)]
                obs = list(map(angle, readings))
                estimated = decode(*obs[1:3])
                assert abs(estimated - float(rate)) < 2e-11
                for n, phi in enumerate(obs):
                    y, _ = mode(n)
                    assert (
                        abs(phi - n * estimated - float(y) * (obs[1] - estimated))
                        < 3e-10
                    )
                samples[name] = dict(
                    rate=str(rate), first_phase=str(steps[1]), bins=readings
                )
            # Add a known mark on separate matched copies. Every till-now
            # unobserved source/park choice receives the same rotation.
            for n in range(DEPTH + 1):
                for t, loops in ((0, 0), (1, 0), (0, -3)):
                    for m, k in ((1, 0), (0, 1), (1, 1), (1, -1)):
                        new = relative(n, route, carrier, scalar, t, loops + m - k)
                        old = relative(n, route, carrier, scalar, t, loops)
                        assert new - old == -Q(route * (m - k), 54) * mode(n)[0]
            routes[str(route)] = dict(first_sign=sign, samples=samples)
        trials.append(dict(arm="LMH"[i], voltage=str(voltage), routes=routes))
    assert sum(abs(n) for f, n in r.FACE.items() if f != 77352) == 34
    return dict(
        unlabelled=window.readings(),
        release=source["release"],
        run=source["run"],
        manifest_sha256=source["manifest_sha256"],
        previous_sha256=sha256(raw).hexdigest(),
        contacts=source["contacts"],
        paths={str(k): w for k, w in ROUTES.items()},
        loop_response_at_one=angular,
        trials=trials,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run(args.full)
    if args.verify:
        assert result == json.loads((HERE / "readings.json").read_bytes())
        print(
            "Verified both parity banks, the secular rates and the signed loop comparison."
        )
    else:
        print(json.dumps(result, indent=2))
