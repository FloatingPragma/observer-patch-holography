"""A signed two-port reply from a stopped release and a final vacancy contact."""

import json
from math import hypot, pi, sin
from pathlib import Path

import sympy as sp

from . import incident_return as inc
from . import joined_light as j

OUT = Path(__file__).with_suffix(".json")
J = (1549354417, 2)
V = (j.d.V, 3)


def chart():
    """Read two more oriented rows on the previously closed faces."""
    _, read = j.d.field()
    weight, lap, s, ports, tree, h = j.chart()
    faces = [
        j.f.cells(read, seed)
        for seed in ((j.d.H, 8), (j.f.G, 1), (j.f.G, 3), (j.f.P, 8), (j.f.P, 0))
    ]
    face = {edge: i for i, cells in enumerate(faces) for edge in cells}
    eye = sp.eye(weight.rows)
    for name, (a, slot) in (("J2", J), ("V3", V)):
        b, live = read(a)[slot]
        back = j.f.OTHER[slot]
        assert live and read(b)[back] == (a, True)
        ports[name] = eye[:, face[a, slot]] - eye[:, face[b, back]]
    assert tree == sp.Matrix.hstack(0 * s, 0 * s, -s, 0 * s, s, 0 * s, 0 * s)
    return weight, lap, sp.Matrix.hstack(s, h), ports


def calibration():
    weight, lap, source, ports = chart()
    # Independent incident settings and a duplicate with different exterior.
    kicks = [48 * ports["J2"], 6 * ports["V3"], 3 * ports["P0"] - 6 * ports["V3"]]
    incident = weight * sp.Matrix.hstack(*kicks)
    assert all(a.is_integer for a in incident)
    assert source.T * incident == sp.Matrix([[1, 0, 1], [0, 1, 0]])
    assert incident[:, 0] != incident[:, 2]
    # Unit magnetic displacements at G3 and H8, with held matter.
    readers = sp.Matrix.hstack(*(ports[k] for k in ("J2", "P0", "P8"))).T
    first = readers * weight * source
    assert first[:2, :].det() != 0 and first[2, :] == sp.zeros(1, 2)
    # P8 on the second write, with every shortest intermediary closed.
    held = -readers[2, :] * weight * lap * weight * source / 3
    return sp.Matrix.vstack(first[:2, :], held)


def exchange(charge, field=0):
    """H with charge in thirds, V vacant, with fixed external readings."""
    g = pi / 4
    w = hypot(g, ((field - charge) ** 2 - field**2) / 216)
    return (g * sin(w) / w) ** 2


def control(charge):
    """V3 launch acts only at the added detector."""
    return -charge * (exchange(charge, 1) - exchange(charge, -1)) / 2


def signed_records(dial):
    """Interrogate the existing incident trials, without the extra contact."""
    raw = json.loads(inc.OUT.read_bytes())
    assert raw["manifest_sha256"] == j.f.MANIFEST

    def odd(stop, column):
        def at(sign):
            rows = raw["T_and_positive_by_sign"][str(sign)]
            ref, cos, *_ = rows[raw["marks"].index(stop)][column]
            return (ref + dial * cos) / raw["scale"]

        return (at(1) - at(-1)) / 2

    # Neither I from 5 to 8 nor H from 8 to 9 has a new contact.
    return odd(9, 0), odd(8, 0) + odd(5, 1)


def response(t, h, channel):
    delta = (3 * exchange(-3) + exchange(1)) * h
    z = channel * sp.Matrix([-4 * t / 3, -delta / 3])
    j2, p0, p8 = map(float, z)
    return dict(T=t, H=h, J2=j2, P0=p0, P8=p8, contrast=p0 / (16 * j2) - 1)


def report():
    gain = calibration()
    rows = [response(*signed_records(d), gain) for d in (-1 / 8, 1 / 8)]
    return dict(
        manifest_sha256=j.f.MANIFEST,
        incident=J,
        second=V,
        control_per_H_charge=[control(1), control(-3)],
        transfer=[[str(x) for x in row] for row in gain.tolist()],
        exchange=[exchange(1), exchange(-3)],
        low=rows[0],
        high=rows[1],
        difference=rows[1]["contrast"] - rows[0]["contrast"],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
