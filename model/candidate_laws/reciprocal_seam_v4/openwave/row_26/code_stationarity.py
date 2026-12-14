"""One delayed-return instrument tests two first-variation premises at once."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from sympy import Matrix

from . import boundary_signals as b
from . import history_entropy as he
from . import live_source as src

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10
SETTINGS = [(1, 1), (2, 1), (3, 1), (5, 1j)]


def regions(rho):
    return [
        rho,
        src.o.region(rho, 1, 4),
        src.o.region(rho, 1, 3),
        src.o.region(rho, 2, 2),
    ]


def generators(ref):
    ks = []
    for marginal in regions(ref):
        p, u = np.linalg.eigh(marginal)
        mask = p > 1e-11
        assert min(p) > -1e-12
        v = u[:, mask]
        ks.append(-(v * np.log(p[mask])) @ v.conj().T)
    return ks


def probes(gates):
    a, c = gates
    plane = src.o.mean_plane()
    for n, phase in SETTINGS:
        z = phase * plane @ np.linalg.matrix_power(c @ a, n)
        p = plane + (z + z.conj().T) / 2
        yield p / np.trace(p).real


def slopes(rho, ks):
    return np.array([np.vdot(k, q).real for k, q in zip(ks, regions(rho), strict=True)])


def decoder(gates, ks):
    lines, _ = b.lines()
    rates = np.array([he.h.signals(line, gates)[he.STOPS] for line in lines])
    costs = np.array([slopes(line, ks) for line in lines])
    return np.linalg.solve(rates, costs)


def certify(table):
    """Allow independent errors of 72 millionths in every entry."""
    measured = Matrix(table) / UNIT
    inv = measured.inv()
    norm = max(sum(map(abs, row)) for row in inv.tolist())
    assert norm < 256 and 4 * 256 * Q(".000072") < Q(".074")
    return str(norm)


def read():
    states, gates = src.inputs()
    ref = states["reference"]
    ks = generators(ref)
    c = decoder(gates, ks)
    norms = abs(c[1:]).sum(axis=0)
    assert np.all(norms < np.array([35, 15, 14, 9]))
    chart = src.shared_relays.preparation(4)
    assert chart["holders"] == [291, 290, 481, 483, 480]
    trials = [ref, *probes(gates)]
    rates = np.array([he.h.signals(s, gates)[he.STOPS] for s in trials])
    contrasts = (rates[1:] - rates[0]) @ c
    direct = [slopes(s - ref, ks) for s in trials[1:]]
    assert np.max(abs(contrasts - direct)) < 1e-11
    table = np.rint(UNIT * contrasts).astype(int).tolist()
    return dict(
        chart=chart,
        calibration={
            f.name: sha256(f.read_bytes()).hexdigest() for f in (he.OUT, b.OUT)
        },
        unit=UNIT,
        regions=["291..480", "290..480", "290..483", "481..483"],
        stops=he.STOPS,
        returns=np.rint(UNIT * rates).astype(int).tolist(),
        coefficients=np.rint(UNIT * c).astype(int).tolist(),
        entropy_differentials=table,
        inverse_norm=certify(table),
        area_calibration=None,
        proper_volume_derivatives=None,
        stress_reading=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
