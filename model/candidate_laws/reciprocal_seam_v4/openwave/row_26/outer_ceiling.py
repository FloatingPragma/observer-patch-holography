"""Match early five-holder transmissions while changing the measured entropy."""

from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np

from . import ceiling_mass, history_control, nested_contraction as nc

m = history_control.live_prompt.echo
OUT = Path(__file__).with_suffix(".json")
ERR = 1e-6


def probe(rho, gates, i):
    j = 4 - i
    k = int(i > 0)
    if k:
        rho = gates[0] @ rho @ gates[0].conj().T
    rest = sum(rho[np.ix_(a, a)] for a in m.ROWS[i])
    ids = np.argsort(m.ROWS[i].ravel())
    delta = np.kron(np.diag([1, -0.5, -0.5]), rest)[np.ix_(ids, ids)]
    c = []
    for n in range(8):
        op = gates[(k + n) % 2]
        delta = op @ delta @ op.conj().T
        c.append(np.trace(delta[np.ix_(m.ROWS[j][0], m.ROWS[j][0])]).real)
    return c


def read():
    states, gates = history_control.distributions()
    sr = nc.h.h.family
    data, _ = sr.inputs()
    mat, c = nc.h.calibration()
    W = np.linalg.inv(mat[:, nc.h.STOPS])

    def decode(rho):
        return nc.h.h.signals(rho, gates)[nc.h.STOPS] @ W

    ranks = np.rint(decode(states[1]) * np.exp(c))
    inputs = [data["uniform"], data["second_harmonic"], states[0]]

    def early(rho):
        raw = probe(rho, gates, 0)
        return [raw[3], raw[5], 1.0]

    coeff = np.array([early(rho) for rho in inputs]).T
    weights = np.linalg.solve(coeff, early(states[1]))
    assert min(weights) > 0.001 and abs(sum(weights) - 1) < 1e-12
    control = sum(w * rho for w, rho in zip(weights, inputs, strict=True))
    rows = {}
    for name, rho in [
        ("reference", states[1]),
        ("weak", data["one_percent"]),
        ("minus", states[0]),
        ("matched", control),
    ]:
        p = decode(rho)
        row = nc.calibrated(p, ranks, W[1:] * ERR / nc.EPS)
        forward, back = probe(rho, gates, 0), probe(rho, gates, 4)
        assert max(abs(np.subtract(forward, back))) < 1e-11
        assert max(abs(np.array(forward[:3]))) < 1e-11
        rows[name] = dict(contrast=nc.h.encode(forward), entropy=row)
    ref = rows["reference"]
    for name in ("weak", "minus", "matched"):
        row = rows[name]
        row["gain_interval"] = nc.contrast(row["entropy"], ref["entropy"])
        assert row["gain_interval"][0] > 0
    d = F(459, 100000)
    earlier = json.loads(nc.OUT.read_bytes())
    assert F(earlier["trials"][1]["outer"]["change"][0], nc.UNIT) > d
    return dict(
        chart=earlier["chart"],
        contrast_unit=nc.h.SCALE,
        entropy_unit=nc.UNIT,
        absolute_rate_error=ERR,
        readings=rows,
        mixture=nc.h.encode(weights),
        conditional_gap=str(d),
        conditional_limits={
            k: str(v) for k, v in ceiling_mass.floors(d, F(99, 100)).items()
        },
        measured_gravitational_mass=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
