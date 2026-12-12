"""One signed, below-line wave crossing a thin row of persistent cold receivers."""

import argparse
import json
from pathlib import Path
import numpy as np

from .. import response as r
from . import causal

HERE = Path(__file__).resolve().parent
BETA = 5 / 4
HEIGHT = np.sqrt(3) / 2
KAPPA = r.old.KAPPA
H = r.old.H
C = r.g.C
PREF = np.sqrt(2) * r.P**2 / (48 * KAPPA)


def band(nu, centre, width):
    """Compact incident amplitude, with high-order zeros at the two ends."""
    return np.maximum(1 - ((nu - centre) / width) ** 2, 0) ** 5


def strengths(nu):
    """Carrier phase and derivative for one row, with range and placement factored out."""
    X, Y = (r.S + 1) / 2, (r.S - 1) / 2
    a = (1 - 1 / r.S) / 2

    def line(x):
        return np.array(
            [x / (x * x - nu * nu), x * (x * x + nu * nu) / (x * x - nu * nu) ** 2]
        )

    return dict(
        cold=PREF * r.ETA * 4 * a * ((1 - a) * line(Y) - 2 * a * line(X)),
        dimer=-PREF * r.ETA * line(r.F) / 2,
        isolated=4 * PREF * 2 * a * line(X),
    )


def readings(t, carrier, tilt, first, second):
    # All time/angle coefficients are returned in their scaled units.
    norm = np.vdot(carrier, carrier).real
    dt = 2 * np.vdot(t * carrier, first).real / norm
    dx = second - first
    bearing = C / (BETA - 1) * np.vdot(tilt, dx).real / np.vdot(tilt, tilt).real
    return dict(clock=dt, angle=bearing)


def retarded(centre, width):
    # Fixed time local calculation without pre-averaging the stationary sectors.
    nodes, weights = np.polynomial.legendre.leggauss(192)
    nu = centre + width * nodes
    amp = weights * band(nu, centre, width)
    amp /= amp.sum()
    t = np.arange(-1200, 1201, dtype=float)
    bank = np.exp(-1j * np.outer(t, nu)) * amp
    m = bank.sum(axis=1)
    tilt = bank @ (1j * nu)
    h = np.array([[17, -r.F / 2, 0], [-r.F / 2, 16, -r.F / 2], [0, -r.F / 2, 17]])
    q = np.diag([-1.0, 0.0, 1.0])
    ground = np.linalg.eigh(h)[1][:, 0]
    rho = np.outer(ground, ground)
    change = 2 * q @ rho @ q - q @ q @ rho - rho @ q @ q
    imaginary = 1j * np.array([[0, 1, 2], [-1, 0, 3], [-2, -3, 0]])

    def trial(initial):
        out = -PREF * r.ETA * causal.evolve(h, q, initial, t, nu, amp)
        result = readings(t, m, tilt, out, out / BETA)
        result["relative_norm"] = np.linalg.norm(out) / np.linalg.norm(m)
        return result

    return dict(
        source=trial(change),
        with_imaginary=trial(change + imaginary),
        imaginary=trial(imaginary),
    )


def compare(centre, width):
    assert 0 < centre - width < centre + width < (r.S - 1) / 2
    nodes, weights = np.polynomial.legendre.leggauss(128)
    nu = centre + width * nodes
    w = band(nu, centre, width)
    assert 2 * width < (r.S - 1) / 2

    def mean(x):
        return (weights * w**2) @ x / ((weights * w**2).sum())

    t = np.arange(-850, 851, 5)
    modes = np.exp(-1j * np.outer(t, nu)) * ((weights * w) / (weights @ w))
    carrier = modes.sum(axis=1)
    phase_tilt = modes @ (1j * nu)
    result = {}
    for key, (phase, group) in strengths(nu).items():
        out = modes @ (1j * nu * phase)
        measurement = readings(
            t, carrier, phase_tilt, out, out if key == "isolated" else out / BETA
        )
        tilt = -C / BETA * mean(nu**2 * phase) / mean(nu**2)
        result[key] = dict(clock=mean(group), phase=mean(phase))
        if key != "isolated":
            result[key].update(angle=tilt, time_domain=measurement)
        else:
            # At fixed density the isolated row contributes equal phase at both stations.
            result[key].update(angle=0.0, time_domain=measurement)
    cold, reference = result["cold"], result["isolated"]
    out = modes @ (1j * nu * strengths(nu)["cold"][0])

    def samples(v):
        return np.stack([v.real, v.imag], axis=-1)[::4].tolist()

    return dict(
        centre=centre,
        width=width,
        ratio=cold["clock"] / reference["clock"],
        predictions=result,
        retarded=retarded(centre, width),
        clock_axis=t[::4].tolist(),
        incident=samples(carrier),
        first=samples(out),
        second=samples(out / BETA),
    )


def row(gain, nu):
    """Finite calendar Green factor of a plane current occupying one row.
    All polarization here is in a single link per direction for this check.
    """
    omega = gain * nu
    q = 2 * np.arcsin(np.sin(omega / 2) / (np.sqrt(2) * H))
    lam = 8 * np.sin(q / 2) ** 2
    # A unit incoming magnetic amplitude. The row consists of one horizontal
    # translation per pitch, with uniform orientations.
    dy = r.g.U[:, 1]
    field = (1 - np.exp(1j * dy * q)) / lam
    current = (
        gain
        * r.P**2
        * nu**2
        / r.old.KAPPA
        * r.ETA
        * r.derived(nu)[0][0]
        * r.AXES[:, 0] ** 2
        * field
    )
    forward = 1j * np.mean(current * (1 - np.exp(-1j * dy * q))) / (4 * H * np.sin(q))
    return dict(step=gain, frequency=nu, phase=forward.imag / nu)


def run():
    return dict(
        beta=BETA,
        speed=C,
        tests=[compare(0.1, 0.04), compare(0.17, 0.055)],
        green=[row(g, 0.1) for g in (0.5, 0.25, 0.125, 0.0625)],
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    result = run()
    if parser.parse_args().verify:
        r.g.verify(result, json.loads((HERE / "traces.json").read_text()))
        print(
            "Verified two wave packets, timing, transverse phase and isolated row calibration."
        )
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
