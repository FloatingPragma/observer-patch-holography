"""Does a differential colour hand response predict a phase of the charged delivery?"""

import argparse
from cmath import phase
from hashlib import sha256
from importlib.util import spec_from_file_location, module_from_spec
import json
from math import cos, exp, sin, sqrt
from pathlib import Path
import subprocess

import numpy as np
import sympy as sp

from .. import measure as light
from ...coherent_reference.measure import phases

HERE = Path(__file__).resolve().parent
ORIGIN = 1553752000
HAND = "8fd8455e3c4a682e2cd0141af48d8b3df25f3e94b788883889504456a055ff28"
H, K, W = 1 / 3, 18, 4
DARK = sp.Matrix([2, -1, -1])
BRIGHT = sp.Matrix([0, 1, -1])
# Variance of 4 B_f / kappa in the blank, for a unit eigenvector component.
VAR = [W**2 * x / (2 * K * om) for x, om in zip(light.LAM, light.OMEGA, strict=True)]
TOTAL = (VAR[0] + 2 * VAR[1]) / 3


def replay(collider, aperture):
    spec = spec_from_file_location("gateway", collider / "science/gateway_clock/gateway.py")
    assert sha256(Path(spec.origin).read_bytes()).hexdigest() == HAND
    gateway = module_from_spec(spec)
    spec.loader.exec_module(gateway)
    assert (gateway.KAPPA, gateway.H) == (K, H)
    assert light.archive(collider) == aperture
    get = light.l.native(light.l.ARCHIVE, collider / "docs/LSS")
    todo, stocks = [light.l.A], {}
    wanted = set(map(int, aperture["charges"]))
    while todo and len(stocks) < len(wanted):
        address, peers, _, _, row, electric = get(todo.pop())
        key = address - ORIGIN
        if address in wanted and key not in stocks:
            stocks[key] = {(1, -3): 5, (1, 1): 1, (1, 0): 4, (0, 0): 0}[row[1], electric[6]]
            todo.extend(peers)
    assert set(stocks) == {i - ORIGIN for i in wanted}
    data = dict(stocks=stocks, faces=[[i - ORIGIN for i in face] for face in aperture["faces"]])
    loops = json.loads(subprocess.check_output(
        ["node", HERE / "loops.mjs", collider], input=json.dumps(data), text=True))
    return loops, gateway


def clock(f, mean, p, gateway=None):
    """p is the probability of one dark photon. The other trials have none."""
    dark = VAR[1] * float(DARK[f]**2 / DARK.dot(DARK))
    signal = W * mean / K
    x = exp(-TOTAL / 2) * cos(signal) * (1 - p * dark)
    m = complex(cos(H), sin(H)*x)
    if gateway is not None:
        # Independent Collider circuit, summing both exits. In the occupied
        # mode the one-photon density multiplies the normal density by z².
        z, weights = gateway.quadrature(32)
        alpha = signal + sqrt(dark) * z[:, None] + sqrt(TOTAL-dark) * z[None, :]
        blue, red = [gateway.exits(alpha, s)[0] for s in (1, -1)]
        joint = np.sum(red.conj() * blue, axis=-1)
        actual = (weights * (1-p+p*z**2)) @ joint @ weights
        assert abs(actual-m) < 2e-14
    return dict(x=round((1+m.real)/2, 12), y=round((1+m.imag)/2, 12),
                radians=round(phase(m), 12))


def fringe(static, power, control=1):
    """Joint arrival and bright vacuum. Both spectator occupations are retained."""
    k = exp(-float(power) / (2*K*light.OMEGA[1])) / 2
    a, b = static
    z = a * (control * b).conjugate()
    # Late relative to early: the spectator's rotation occurs in both arms.
    return dict(marked=round(k, 12), in_phase=round(k*(1+z.real), 12),
                quadrature=round(k*(1+z.imag), 12), radians=round(phase(z), 12))


def compare(aperture, gateway=None):
    fields, m = light.geometry(aperture)
    arm = aperture["controls"][0]
    low, high = light.projections(m, arm, fields[light.A], fields[light.B])
    assert low == 0 and high == sp.Rational(18, 7)
    assert m.T * sp.Matrix(list(map(sp.Rational, arm["kick"]))) == 3 * BRIGHT
    assert DARK.dot(BRIGHT) == 0
    for v in (DARK, BRIGHT):
        assert m.T*m*v == 7*v
    # Both native loops run opposite to the positive face boundary.
    b_mean = -int(arm["magnetic"][1])
    assert b_mean == 1
    a, b = [light.step_phase(fields[j]) for j in [light.A, light.B]]
    out = []
    for p in (0, .5, 1):
        left = clock(0, 0, p, gateway)
        right = clock(1, b_mean, p, gateway)
        out.append(dict(occupation=p, late_A=left, early_B=right,
                        B_minus_A=round(right["radians"]-left["radians"], 11)))
    # At the readout the added magnetic means are (2t, -t, -t) in
    # the archive orientations. The loop orientations reverse these.
    controls = []
    for t in (-1, 0, 1):
        left = clock(0, -2*t, 0, gateway)
        right = clock(1, b_mean+t, 0, gateway)
        controls.append(dict(displacement=t, late_A=left, early_B=right,
                             B_minus_A=round(right["radians"]-left["radians"], 11)))
    # The antipodal turn at B is a separate calibrated control on the pulse.
    return dict(readings=out, coherent=controls, change_in_difference=round(
        out[-1]["B_minus_A"] - out[0]["B_minus_A"], 10),
        common_fringe=fringe((a, b), high),
        turn_at_B=fringe((a, b), high, phases(1)[5]),
        dark_face_vector_before_normalization=list(map(int, DARK)),
        bright_face_vector_before_normalization=list(map(int, BRIGHT)),
        rest_energy=None)


def run(collider):
    source = (light.HERE / "light.json").read_bytes()
    receipt = json.loads(source)
    aperture = receipt["aperture"]
    loops, gateway = replay(collider, aperture)
    return dict(release=light.l.RELEASE, run=light.l.RUN, manifest_sha256=light.l.MANIFEST,
                lead=receipt["lead"], light_sha256=sha256(source).hexdigest(),
                gateway_sha256=HAND, origin=ORIGIN, loops=loops,
                scope="Calculated terminal readings on separate, matched three-face replicas.",
                **compare(aperture, gateway))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("collider", type=Path)
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    if not __debug__:
        raise SystemExit("Use assertions")
    body = json.dumps(run(args.collider.resolve()), indent=2) + "\n"
    path = HERE / "clock.json"
    if args.verify:
        assert body == path.read_text()
    else:
        path.write_text(body)
