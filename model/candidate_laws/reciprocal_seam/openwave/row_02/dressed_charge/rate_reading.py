"""One-kick test on the charged guide using separate position, return and current banks."""

import argparse
import json
from math import asin, atan2, cos, exp, hypot, pi, sin, sqrt
from pathlib import Path

import numpy as np

from . import fork, impulse, moving_clock, native_arm, recoil_clock

RECEIPT = Path(__file__).with_name("rate.json")
CELL = recoil_clock.CELL
SITE = impulse.SITE
PAD = 1e-10


def acquire(kick, gain=1., offset=0.):
    """Expected binary readings on the finite open path. No clock model enters."""
    values, modes = recoil_clock.spectrum(False, gain)
    turns = np.exp(-1j*np.outer([0., 3., 4.], values+offset))

    def flight(phase, angle):
        carrier = (1j)**SITE * phase
        ray = np.array([cos(angle), sin(angle)])
        start = carrier * ray[SITE % 2] / sqrt(33)
        history = (turns * (modes.T @ start)) @ modes.T
        local = history[1, CELL]*carrier[CELL].conj()
        return local, np.dot(ray, local), np.sum(abs(history[[0, 2], 33:])**2, axis=1)

    # Calibrate the positive branch by two quadratures on even-only launches.
    (a, b), _, _ = flight(kick, 0.)
    keep = abs(a)**2 + abs(b)**2
    p, u = abs(b)**2/keep, (a.conjugate()*b).real/keep
    angle = atan2(p, u)/2
    (a, b), moving, (before, after) = flight(kick, angle)
    _, rest, _ = flight(impulse.pulse(0), 0.)
    pair = abs(a)**2 + abs(b)**2
    kept = (abs(moving)**2 + abs(rest)**2)/2
    z = moving*rest.conjugate()/kept
    return dict(calibration_odd=p, calibration_plus=.5+u, calibration_keep=keep,
                X=(1+z.real)/2, Y=(1+z.imag)/2, return_keep=kept,
                even=abs(a)**2/pair, cell_keep=pair, before=before, after=after)


def decode(q, data):
    """Read K, v and the signed occupancy r before testing a clock interpretation."""
    x, y = 2*data["X"]-1, 2*data["Y"]-1
    k = -atan2(y, x)/3
    v = 66*(data["after"]-data["before"])/4
    r = 2*data["even"]-1
    if hypot(x, y) < .999 or not (0 < r < 1 and 0 < k < pi/3):
        raise ValueError("Unresolved return or occupancy")
    return dict(K=k, v=v, r=r, inferred_scale=k*r/(1-r),
                ratio=q*v/(k*(1+r)), discrepancy=k*(1+r)-q*v)


def resolution(shots=2**41, d=1.35e-6):
    """Prospective errors for two launches with seven conditional estimates apiece."""
    a = asin(sqrt(2)*(d+PAD)/.025)/2
    dk = (asin(2*a*a+PAD) + asin(2*sqrt(2)*d/.999))/3
    dv = 2*a + 33*d + PAD
    dr = 2*a + 2*d + PAD
    return dict(accepted_per_setting=shots, frequency_error=d,
                failure_bound=28*exp(-2*shots*d*d), launch_error=a,
                K_error=dk, v_error=dv, r_error=dr,
                discrepancy_error=1.66*dk+(.028+dk)*dr+dv/18)


def run(archive=None):
    wiring, _ = fork.source(archive)
    path, _ = native_arm.source()
    panels = []
    budget = resolution()
    for label, q, kick in (
        ("one electrode hold", 1/18, impulse.pulse(1)),
        ("first paired carrier", pi/66, np.exp(1j*pi*SITE/66)),
    ):
        np.testing.assert_allclose(kick, np.exp(1j*q*SITE), rtol=0, atol=1e-13)
        data = acquire(kick)
        reading = decode(q, data)
        signal = hypot(data["calibration_odd"], data["calibration_plus"]-.5)
        if not (signal > .025 + PAD and reading["K"] < .028 and reading["r"] < .66
                and reading["discrepancy"] > 2*budget["discrepancy_error"]):
            raise ValueError("Outside the stated precision window")
        panels.append(dict(launch=label, q=q, signal=signal, probabilities=data, **reading))
    squares = impulse.programme()[0]
    np.testing.assert_array_equal(squares, [238, 235]*33)
    return dict(release="20261203-electric-seams-v1", level=wiring["level"], seed=wiring["seed"],
                manifest_sha256=fork.MANIFEST_SHA, journal_sha256=fork.JOURNAL_SHA,
                entrance=list(path[:2]), readers=list(path[CELL]),
                scope="Finite replica predictions. No measured proper clock or sampled counts.",
                gain=1, squared_field_even_odd=squares[:2].tolist(), panels=panels,
                boundary_amplitude=moving_clock.boundary(), prospective=budget)


def report(archive=None):
    result = run(archive)
    for panel in result["panels"]:
        for group in (panel["probabilities"], panel):
            for key, value in group.items():
                if isinstance(value, (float, np.floating)):
                    group[key] = round(float(value), 11)
    return json.dumps(result, indent=2, allow_nan=False) + "\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", help="Electric observations directory for manifest checks")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    output = report(args.archive)
    if args.verify:
        if RECEIPT.read_text() != output:
            raise SystemExit("Charge comparison differs from rate.json")
    else:
        print(output, end="")
