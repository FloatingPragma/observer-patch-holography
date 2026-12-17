"""Recover the unitary part of the last contact from two measured Pauli rows."""

import json
from math import atan2, hypot, sqrt
from pathlib import Path

import numpy as np

INPUT = Path(__file__).resolve().parents[1] / "row_13" / "branch_energy.json"
OUT = Path(__file__).with_suffix(".json")


def rows(data, unit, eps):
    """Two pullbacks and error radii in the (54,45) convention."""
    (a, b), odd, _, at_end, high = (np.array(r) / unit for r in data)
    c = odd[3] - odd[2] + 1j * (odd[4] - odd[5])
    dc = 2 * sqrt(2) * eps
    if min(a, b) <= eps or abs(c) <= dc:
        raise ValueError("unresolved flagged overlap")

    def pauli(d):
        m = (d[2] - d[3] + 1j * (d[5] - d[4])) / (2 * c)
        u, v = d[0] / a, d[1] / b
        row = np.array([-2 * m.real, 2 * m.imag, v - u])
        planar = 2 * (sqrt(2) * eps + dc * abs(m)) / (abs(c) - dc)
        third = eps * ((1 + u) / (a - eps) + (1 + v) / (b - eps))
        return row, hypot(planar, third)

    return pauli(at_end), pauli(high)


def recover(data, unit, eps):
    """Orthonormalize only to select a centre. Include the adjustment in its error."""
    (x, dx), (z, dz) = rows(data, unit, eps)
    u = x / np.linalg.norm(x)
    v = np.cross(z, u)
    v /= np.linalg.norm(v)
    r = np.stack([u, v, np.cross(u, v)])
    error = [dx + np.linalg.norm(x - r[0]), dz + np.linalg.norm(z - r[2])]
    # Positive exponent T=exp(i h.sigma) rotates states through -2|h|.
    axis = np.array([r[1, 2] - r[2, 1], r[2, 0] - r[0, 2], r[0, 1] - r[1, 0]])
    angle = atan2(np.linalg.norm(axis), np.trace(r) - 1)
    h = angle * axis / (2 * np.linalg.norm(axis))
    return {
        "rotation": r.tolist(),
        "row_bounds": list(map(float, error)),
        "angle": angle,
        "generator": h.tolist(),
    }


def report():
    data = json.loads(INPUT.read_bytes())
    assert data["launch"] == ["N", "P", "1", "-1", "i", "-i"]
    assert data["rows"] == ["pair_N_P", "odd_B", "high_B", "odd_C", "high_C"]
    error = 1e-5
    return {
        "manifest": data["manifest"],
        "homes": data["homes"][-2:],
        "error_per_rate": error,
        **{k: recover(data[k], data["unit"], error) for k in ("free", "flip")},
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
