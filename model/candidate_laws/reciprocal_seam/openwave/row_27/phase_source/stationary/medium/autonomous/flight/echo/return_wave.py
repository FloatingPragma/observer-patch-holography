"""One local send-and-return clock, coherent reflected phases and path controls."""

import argparse
import json
from pathlib import Path
import numpy as np
from .. import packet as p
from ...clock import hand

HERE = Path(__file__).resolve().parent
FIRST = 4096
GAP = 10


def clock():
    # Isolated ground pulse, from the measured sector frequencies, using no echo.
    data = json.loads((hand.HERE / "readings.json").read_text())
    z = hand.impulse(np.array(data["readings"]["ground"]["counts"]))
    rate = np.arccos(z[2] / (2 * z[1]))
    np.testing.assert_allclose(rate, hand.X, atol=1e-12)
    return rate / (2 * np.pi)


def paths(nu, alpha=1, reverse=False):
    # A positive launch and the coherent backward wave. Both reflection
    # coefficients have opposite sign from the forward scattered field.
    # Horizontal axis at 30 degrees, upward along lattice direction 2.
    # Every component has the same passive cold opening. The nearer row
    # has its dual contact normal to the row. The farther one turns by 60 degrees.
    x = (1 + p.r.S) / 2
    a = (1 - 1 / p.r.S) / 2
    blank = 2 * a * x / (x * x - nu**2)
    delta = p.strengths(nu)["cold"][0] / p.PREF
    pref = p.r.P**2 / (4 * p.KAPPA * p.r.old.GAMMA**1.5)
    vx = (p.r.AXES[0] + p.r.AXES[1]) / np.sqrt(3)
    vy = p.r.AXES[2]

    def row(j):
        b = p.r.AXES[j]
        return (
            -1j * nu * pref * (b @ vy) ** 2 * np.stack([blank, (b @ vx) ** 2 * delta])
        )

    near, far = row(2), row(1)
    return (far, alpha * near) if reverse else (near, alpha * far)


def compare(centre, width):
    nu0, w = np.polynomial.legendre.leggauss(160)
    nu = centre + width * nu0
    q = p.band(nu, centre, width)
    t = np.arange(-900, 901, 2)
    modes = np.exp(-1j * np.outer(t, nu)) * (w * q / (w @ q))

    def read(arm):
        m, u = arm
        b = modes @ m
        y = modes @ u
        tilt = modes @ (1j * nu * m)
        n = np.vdot(b, b).real
        base = np.vdot(b, t * b).real / n
        measured = p.readings(t - base, b, tilt, y, y / p.BETA)
        # Intensity, as distinct from the coherent returned amplitude.
        return dict(
            elapsed=FIRST + base, cycles=clock() * measured["clock"], **measured
        )

    near, far = paths(nu)
    phase = np.exp(1j * nu * GAP)
    total = near + phase * far
    rev = paths(nu, reverse=True)

    def trace(z):
        return np.stack([z.real, z.imag], axis=1)[::10].tolist()

    return dict(
        centre=centre,
        width=width,
        both=read(total),
        first=read(near),
        second=read(phase * far),
        swapped=read(rev[0] + phase * rev[1]),
        coincident=read(near + far),
        identical=read(near * (1 + phase)),
        half_second=read(near + phase * far / 2),
        axis=t[::10].tolist(),
        blank=trace(modes @ total[0]),
        change=trace(modes @ total[1]),
    )


def run():
    return dict(
        ticks=clock(),
        first=FIRST,
        spacing=GAP,
        records=[compare(0.1, 0.04), compare(0.17, 0.055)],
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    result = run()
    if parser.parse_args().verify:
        p.r.g.verify(result, json.loads((HERE / "traces.json").read_text()))
        print("Verified both local echoes, orientation and single-path controls.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
