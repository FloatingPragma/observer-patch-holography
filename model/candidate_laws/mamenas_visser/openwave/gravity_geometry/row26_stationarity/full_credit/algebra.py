"""Certify, from the native golden rotations, isolated irreducible rotations at each port."""

from decimal import Decimal, ROUND_FLOOR
from itertools import combinations
import json
import math
from pathlib import Path
import argparse

from mpmath import iv
from run import law

ROOT = Path(__file__).resolve().parent
iv.dps = 60
PHI = (1 + iv.sqrt(5)) / 2
PORTS = (
    (0, 1, 2),
    (1, 2, 0),
    (-1, -2, 0),
    (0, -1, -2),
    (1, -2, 0),
    (2, 0, 1),
    (-2, 0, -1),
    (-1, 2, 0),
    (0, 1, -2),
    (2, 0, -1),
    (-2, 0, 1),
    (0, -1, 2),
)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    return iv.matrix(
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    )


def frame(g):
    return [
        iv.matrix([i if abs(i) <= 1 else (g if i > 0 else -g) for i in vec])
        for vec in PORTS
    ]


def native_rotation(a, b):
    w = -(iv.pi / 20) * (iv.sqrt(2) * (a + b) + cross(a, b))
    skew = iv.matrix([[0, -w[2], w[1]], [w[2], 0, -w[0]], [-w[1], w[0], 0]])
    length = iv.sqrt(dot(w, w))
    return (
        iv.eye(3)
        + skew * iv.sin(length) / length
        + skew * skew * (1 - iv.cos(length)) / length**2
    )


def axis_witness(a, b):
    rotation = a * b * a.T * b.T
    return iv.matrix(
        [
            rotation[2, 1] - rotation[1, 2],
            rotation[0, 2] - rotation[2, 0],
            rotation[1, 0] - rotation[0, 1],
        ]
    )


def compact(val):
    step = Decimal("0.000000000001")
    lower = (Decimal(str(float(val.mid))) / step).to_integral_value(
        rounding=ROUND_FLOOR
    ) * step - step
    upper = lower + 3 * step
    assert iv.mpf(str(lower)).b <= val.a and iv.mpf(str(upper)).a >= val.b
    return [str(lower), str(upper)]


def run():
    primary = frame(PHI)
    edges = [
        e
        for e in combinations(range(12), 2)
        if (lambda v: v.a < 4.01 and v.b > 3.99)(
            dot(primary[e[0]] - primary[e[1]], primary[e[0]] - primary[e[1]])
        )
    ]
    assert len(edges) == 30 and set(edges) == set(law.LABELLING)
    panels = []
    for sector, positions in enumerate((primary, frame(1 - PHI))):
        gates = {e: native_rotation(positions[e[0]], positions[e[1]]) for e in edges}
        recorded_positions = law.port_vectors()[sector]
        assert all(
            abs(float(site[k].mid) - recorded_positions[i, k]) < 1e-13
            for i, site in enumerate(positions)
            for k in range(3)
        )
        # Tie the analytic interval formula to the implementation independently
        # on every admitted internal seam and both triplets.
        for edge, gate in gates.items():
            native = sum(law.seam_kraus(edge, math.sqrt(2)))
            assert all(
                abs(float(gate[i, j].mid) - native[3 * sector + i, 3 * sector + j])
                < 3e-14
                for i, j in ((i, j) for i in range(3) for j in range(3))
            )
        for port in range(12):
            incident = [e for e in edges if port in e]
            assert len(incident) == 5
            words = {
                pair: axis_witness(gates[pair[0]], gates[pair[1]])
                for pair in combinations(incident, 2)
            }
            choices = []
            for u, v in combinations(words, 2):
                x = cross(words[u], words[v])
                sq = dot(x, x)
                choices.append((float(sq.mid), u, v, sq))
            _, u, v, bound = max(choices, key=lambda z: z[0])
            assert bound.a > 0
            panels.append(
                dict(
                    port=port,
                    sector=sector,
                    first=u,
                    second=v,
                    axis_cross_squared=compact(bound),
                )
            )
    return dict(
        precision=iv.dps,
        words_checked_per_port=45,
        panels=panels,
        minimum_certified_lower=min(float(v["axis_cross_squared"][0]) for v in panels),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    result = run()
    data = json.dumps(result, indent=2) + "\n"
    file = ROOT / "algebra.json"
    if cli.parse_args().write:
        file.write_text(data)
    else:
        assert json.loads(data) == json.loads(file.read_bytes())
    print(
        "Local irreducibility certified at 12 ports in 2 triplets. Minimum squared-axis witness:",
        result["minimum_certified_lower"],
    )
