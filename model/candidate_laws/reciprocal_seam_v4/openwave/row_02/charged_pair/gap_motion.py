"""Recover the joint mobile lines from the two arms released together."""

from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.linalg import schur

from . import gap
from .formation import cli, flight, terminal, visits, waves
from .formation_meter import signs
from .gap_meter import bounds, iv, price

# Left deficit and right lower are indexed outwards from the join.
INPUTS = tuple(product(range(6), repeat=2))
OUTPUTS = tuple(product((2, 3), repeat=2))
PITCHES = (0., -.02, .02, -.5, .5, -1., 1., -1.5, 1.5)


def reports(source, unit, right):
    """Use only the original join for preparation and terminal interference."""
    rates = []
    for i, j in INPUTS:
        v = unit @ source[gap.route(i, j)]
        rates.extend(right(v[gap.route(a, b)]) for a, b in OUTPUTS)
    return rates


def kernel(bank, launch, pitch):
    ref = signs([launch], 1)[0]
    if abs(ref) < .99:
        raise ValueError("Missing launch")
    data = signs(bank, len(INPUTS)*len(OUTPUTS))/ref
    if max(abs(data)) > 1+6.1e-9:
        raise ValueError("Unphysical return")
    out = np.zeros((4, 4), complex)
    for (i, j), row in zip(INPUTS, data.reshape(-1, 4), strict=True):
        phase = np.exp(1j*pitch*(i//2+j//2-2))
        out[:, 2*(i%2)+j%2] += phase*row
    return out


def resolve(bank, launch, pitch):
    """Resolve both signs near the origin. Two upper branches can wrap together."""
    matrix = kernel(bank, launch, pitch)
    t, basis = schur(matrix, output="complex")
    if (np.linalg.norm(basis.conj().T @ basis-np.eye(4)) > 1e-11 or
            np.linalg.norm(matrix-basis @ t @ basis.conj().T) > 1e-11 or
            np.linalg.norm(matrix.conj().T @ matrix-np.eye(4)) > 5e-7 or
            np.linalg.norm(np.triu(t, 1)) > 5e-7):
        raise ValueError("Unresolved interior action")
    angles = np.sort(np.angle(np.diag(t)))
    near = angles[abs(angles) < 1.]
    if (len(near) != 2 or not near[0] < -.0001 < .0001 < near[1]
            or np.sum(abs(angles) > 3) != 2):
        raise ValueError("Unresolved signed pair")
    return [bounds(iv.mpf(a)/2+iv.mpf([-.0000007, .0000007])) for a in near]


def predict(g, pair_price, pitch):
    """Only the stationary charge gap and an isolated contact gain enter."""
    w = g+pair_price/2
    p = (g*iv.sin(w)/w)**2
    x = iv.cos(2*w)+p*(1-iv.cos(pitch))
    angle = iv.atan2(iv.sqrt(1-x**2), x)
    return bounds(angle-2*g)


def intercept(tests, sign, multiple):
    """Ask which single-end rest price two changes require at *any* speed."""
    by_pitch = {t["pitch"]: t["observed"] for t in tests}
    rest = iv.mpf(by_pitch[0.][1])
    # The low-low pair crosses zero between .02 and .5. The positive
    # phase at the higher pitches would give a decrease in energy.
    a = rest-iv.mpf(by_pitch[sign*.5][0])
    b = rest-iv.mpf(by_pitch[sign*.5*multiple][0])
    r = multiple**2
    if not (a.a > 0 and b.a > a.b and (r*a-b).a > 0):
        raise ValueError("No resolved positive branch")
    return bounds((b**2-r*a**2)/(2*(r*a-b)))


def read(mounted=False):
    data = Path(gap.__file__).with_suffix(".json").read_bytes().replace(b"\r\n", b"\n")
    receipt = json.loads(data)
    layers = visits(waves.wiring(mounted))
    trials = []
    for row in receipt["panels"]:
        g, _, _ = price(row["local"])
        stationary = gap.meter.gap(row["filtered"])
        right = terminal(row["bridge"])
        source, sweep = flight(row["field"], row["bridge"], layers)
        assert right(source) == row["opening"]
        rates = reports(source, sweep(1, 1), right)
        # Repeated terminal rates are stored once. Preserve all 144 lookups.
        unique = sorted(set(map(tuple, rates)))
        tests = [dict(pitch=k, predicted=predict(g, stationary, k),
                      observed=resolve(rates, row["opening"], k)) for k in PITCHES]
        fits = [[intercept(tests, sign, n) for n in (2, 3)] for sign in (-1, 1)]
        trials.append(dict(field=row["field"], rates=list(map(list, unique)),
                           index=[unique.index(tuple(r)) for r in rates], tests=tests,
                           required_intercepts=fits))
    return dict(gap_sha256=sha256(data).hexdigest(), panels=trials)


if __name__ == "__main__":
    cli(read, __file__)
