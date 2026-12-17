"""Compare two internal excitations using the same local positive-charge bit."""

import json
from pathlib import Path

import numpy as np

from . import uniform as u

HERE = Path(__file__).parent
# Inverse-iteration shifts only. Neither angle enters the port decoder.
SECOND = {"N": 1925422536, "P": 3067949827}
STOPS = (0, 1, 5)
SIGNS = (1, -1, 1j, -1j)


def fringe(raw):
    a, b, x, y = raw
    return (a - b + 1j * (y - x)) / 2


def prices(g, layer, x):
    """First and second moments from cuts, compatible odd flags and signed bins."""
    v = g.y[:, None]
    e, e2 = [(abs(x) ** 2 * v**j).sum(0) for j in (1, 2)]
    total = np.zeros_like(x)
    mixed = np.zeros(x.shape[1])
    for j in layer:
        s, ix = g.gates[j]
        swapped = s @ x
        total += (x - swapped) / 2
        mean = (v + v.reshape(-1, 5)[ix].reshape(-1, 1)) / 2
        # Mean electric price is constant on the two orders, measurable with S.
        mixed += e - (x.conj() * mean * swapped).sum(0).real
    unit = np.pi / 2
    first = e + unit * (x.conj() * total).sum(0).real
    second = e2 + unit**2 * (abs(total) ** 2).sum(0) + unit * mixed
    return first, second - first**2


def lines(g, label, ref):
    first = ref[label]["duration_and_phase"][1]
    cols = []
    for angle in (first, SECOND[label]):
        v, _ = u.profile.line(
            g,
            {"unit": ref["unit"], label: {"phase": angle}},
            label,
            4 if label == "N" else 5,
        )
        cols.append(v)
    x = np.column_stack(cols)
    np.testing.assert_allclose(x.conj().T @ x, np.eye(2), atol=1e-10, rtol=0)
    # One local positive bit. Fix the free phase by the maximum at stop zero.
    bit = np.repeat(g.data[0][:, 5] == 1, 5)
    x[:, 1] *= np.exp(-1j * np.angle(np.vdot(*x[bit].T)))
    return x, bit


def trial(g, label, ref):
    x, bit = lines(g, label, ref)
    charge = np.zeros((2, 2))
    ports = []
    for n in range(max(STOPS) + 1):
        if n in STOPS:
            a, b = x[bit].T
            ports.append([np.linalg.norm(a + z * b) ** 2 / 2 for z in SIGNS])
        if n == max(STOPS):
            break
        for layer in u.split_cost.LAYERS:
            if n == 0:
                charge += prices(g, layer, x)
            x = g.layer(layer) @ x
    return {
        "price": u.record(charge[0]),
        "sum_variance": u.record(charge[1]),
        "ports": u.record(np.asarray(ports)),
    }


def report():
    reg = u.chart()
    u.profile.register(dict(reg, active=list(map(list, u.split_cost.LAYERS))))
    g = u.profile.source.guide(False)
    u.embedding(g)
    ref = json.loads((HERE / "profile.json").read_bytes())
    assert ref["manifest"] == reg["manifest"]
    return {
        "manifest": reg["manifest"],
        "holder": reg["holders"][5],
        "unit": u.UNIT,
        "stops": list(STOPS),
        **{label: trial(g, label, ref) for label in SECOND},
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
