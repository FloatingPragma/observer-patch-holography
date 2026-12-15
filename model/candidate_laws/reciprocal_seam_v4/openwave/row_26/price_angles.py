"""Angular cap moments from prices on nine holders, with and without a prior reading."""

from math import lcm
from pathlib import Path
import json

import sympy as sp

from . import angular_caps as caps
from . import price_noise

n = caps.n
OUT = Path(__file__).with_suffix(".json")
PAIR = {"GH": "GI", "BF": "AB"}
MIX = sp.Matrix([113, -75]) / 188
BLANK = sp.Matrix([12, 6, 6, 3]) / 27
MAP = sp.Matrix([[-137, 151], [-121, 113]])
MAP = sp.diag(sp.Rational(1, 1800), sp.Rational(1, 7680)) * MAP


def drive(column):
    """Centred Hermitian Fourier components of the sweep per unit dial."""
    power = n.powers()
    den = lcm(*(int(x.q) for x in column))
    weights = [int(den * x) for x in column]
    out = []
    for table in power:
        a = sum(c * table[k] for c, k in zip(weights, (1, 5, 2, 4), strict=True))
        out.append(42 * a - a.trace() * n.EYE.astype(object))
    return (*out, den * 42**2 * n.DEN)


def sweep(source):
    """Unmeasured evolution. At an internal turn also predict a separate two-bit test."""
    a, b, den = source
    active, switches = {}, {}

    def trace(op, divisor):
        x, y = n.read((a, b), op)
        assert not y
        return sp.Rational(x, den * divisor)

    for edge in n.VISITS:
        s = n.swap(edge)
        p = n.EYE - s
        active[edge] = trace(p, 2)
        if edge in PAIR:
            q = n.EYE - n.swap(PAIR[edge])
            u = active[edge]
            v = trace(q + s @ q @ s, 4)
            joint = trace(p @ q @ p, 8)
            bits = sp.Matrix(
                [trace(n.EYE, 1) - u - v + joint, v - joint, u - joint, joint]
            )
            c, w = u + 2 * v, u + v - 2 * joint
            assert w == trace(price_noise.changed(edge, PAIR[edge]), 4)
            assert c == trace(p + q + s @ q @ s, 2)
            switches[edge] = dict(
                bits=list(bits), C=c, switch=w, moments=list(MAP * sp.Matrix([c, w]))
            )
        a, b = a + s @ a @ s - s @ b + b @ s, b + s @ b @ s + s @ a - a @ s
        den *= 2
    assert all(active[x] == active[y] for x, y in PAIR.items())
    return dict(active=active, switches=switches)


def report():
    cols = sp.Matrix(caps.u.axes()["drive_for_unit_step"])
    assert sum(map(abs, MIX)) == 1
    columns = cols * sp.diag(MIX, MIX)
    changes = {}
    for j, end in enumerate(n.REGIONS):
        result = sweep(drive(columns[:, j]))
        for i, edge in enumerate(PAIR):
            row = result["switches"][edge]
            assert row["moments"] == [sp.Rational(-31, 7520000) * int(i == j), 0]
            assert all(a > abs(b) for a, b in zip(BLANK, row["bits"], strict=True))
        changes[end] = result
    assert max(changes["BFA"]["active"].values()) < 0
    return dict(
        release=n.reg.RELEASE,
        manifest_sha256=n.reg.DIGEST,
        holders=json.loads(n.OUT.read_bytes())["holders"],
        visits=price_noise.LAYERS,
        drive=list(MIX),
        bit_order=["00", "01", "10", "11"],
        blank_bits=list(BLANK),
        per_unit=changes,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, default=str) + "\n")
