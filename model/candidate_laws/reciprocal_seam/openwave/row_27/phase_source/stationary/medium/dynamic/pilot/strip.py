"""Pass a short magnetic signal across the exterior station row."""

import argparse
from pathlib import Path
import json

import numpy as np

from .. import compare as c, pulses

HERE = Path(__file__).resolve().parent
g = c.g
H = c.old.H
WIDTH = 20
SENDER = 2
LENGTH = 37
T = np.arange(LENGTH + 1)
HEIGHT = np.sqrt(3) / 2
DETECTOR = 4
CENTRE = 21
OFFSETS = np.arange(-2, 3)
X = np.arange(-WIDTH, WIDTH + 1)


def exterior():
    settings, sites, table = c.source()
    E, _, _, G = g.grids(1024)
    mid = 48
    points = np.c_[mid + X, 0 * X]
    offsets = (points[:, None, None, :] - c.OFFSETS[None, :, :, :]).reshape(-1, 2)
    offsets = np.vstack([offsets, [0, 0]])
    F, _, (D, Y) = g.propagate(G, offsets, max(g.TIMES) + LENGTH, single=True)
    auto = D[:3, -1, 0, 0] + 1j * np.array([0, 1 / 324, 1 / 243])
    cal = pulses.calibrate(auto)
    z = (D[:, :-1] + 1j * Y[:, :-1]).reshape(len(D), len(points), 2, 6, 6, 6)
    z = np.diagonal(z, axis1=3, axis2=4).swapaxes(-1, -2)
    z = z - np.roll(z, -1, axis=-1)
    # Switch the source on only from row record 12. Every source insertion
    # that could affect this record has lag at most 24 by the last current.
    assert not np.any(z[:25].imag)
    active = np.empty((2, LENGTH, len(X), 6, 3))
    diagonal = np.zeros_like(active)
    for i, pos in enumerate(points):
        cross = c.prices(E, sites, table, pos)
        for j, start in enumerate(g.TIMES):
            for t in range(LENGTH):
                n = start + t
                if t < 2:
                    for k in range(t + 1):
                        v = (
                            F
                            * c.factor(
                                z[:, i], n - k, cross, settings["bonds"], [1], 0
                            ).real
                        )
                        active[j, t, i, :, k] = (1 - 3 * k) * v
                    active[j, t, i, :, t + 1 :] = 0
                else:
                    active[j, t, i], diagonal[j, t, i] = c.transfer(
                        z[:, i], n, cross, settings["bonds"], auto, cal
                    )
    return active, diagonal, cal


def pilot(direction=1, centre=CENTRE, carrier=1.45, spread=0.46):
    """Incident analytic pair of real pilot records. Put its centre on the detector."""
    k = np.linspace(0.15, 3.2, 81)
    density = np.exp(-0.5 * ((k - carrier) / spread) ** 2)
    density /= density.sum()
    lam = 8 * np.sin(HEIGHT * k / 2) ** 2
    omega = 2 * np.arcsin(np.sqrt(lam) / 6)
    target = direction * DETECTOR
    p = np.exp(-1j * (T[:, None] - centre) * omega) * density
    # The measured magnetic variable is -B=C' U. The incident integrated flux is C p/lambda.
    a = np.exp(1j * (g.U[:, 1, None] - target) * direction * HEIGHT * k)
    waves = p @ ((a - np.roll(a, -1, axis=0)) / lam).T
    source = p @ np.exp(-1j * HEIGHT * (SENDER + DETECTOR) * k)
    return waves, p.sum(axis=1), -1j * p @ omega, 1j * p @ k, source


def propagate(w, waves, direction=1, detector_row=DETECTOR):
    """Sum signed write currents and propagate all waves linearly to the array."""
    lag = np.arange(LENGTH)[:, None] - np.arange(3)
    U = np.where(lag[:, :, None] >= 0, waves[lag], 0)
    current = -(c.P**2 / (2 * c.old.KAPPA)) * np.einsum("txja,taj->txj", w, U) / 6
    origin = WIDTH + LENGTH + 4
    past = np.zeros((2 * origin + 1, 2 * origin + 1), complex)
    field = past.copy()
    detector = (
        np.array(
            [
                OFFSETS - direction * detector_row // 2,
                direction * detector_row + 0 * OFFSETS,
            ]
        )
        + origin
    )
    incoming = np.zeros((LENGTH + 1, len(OFFSETS)), complex)
    for t in range(LENGTH):
        nxt = (
            2 * field
            - past
            + H**2
            * (sum(np.roll(field, tuple(u), axis=(0, 1)) for u in g.U) - 6 * field)
        )
        # One current crossing the dual faces with offsets u_j,u_{j+1}.
        for j, (x, y) in enumerate(g.U):
            nxt[origin + X + x, origin + y] += H * (
                current[t, :, j] - current[t, :, j - 1]
            )
        past, field = field, nxt
        incoming[t + 1] = field[tuple(detector)]
    return incoming


def read(signal, base, dt, tilt):
    """Pulse translation with free overall gain and array tilt, calibrated on the same band."""
    middle = signal[:, 2]
    a = base @ base.conj()

    def perpendicular(q):
        return q - base * (base.conj() @ q / a)

    derivative = perpendicular(dt)
    tau = -np.vdot(derivative, middle).real / np.vdot(derivative, derivative).real
    angle = signal @ OFFSETS / (OFFSETS @ OFFSETS)
    change = (np.vdot(tilt, angle) / np.vdot(tilt, tilt)).real
    phase = (np.vdot(base, middle) / np.vdot(base, -dt)).real
    mean = np.sum(T * abs(base) ** 2) / a.real
    moment = 2 * np.vdot((T - mean) * base, middle).real / a.real
    direct = 2 * np.vdot((T - mean) * base, -dt).real / a.real
    noise = perpendicular(middle) + tau * derivative
    shape = np.linalg.norm(noise) / max(np.linalg.norm(perpendicular(middle)), 1e-22)
    angular = (
        np.linalg.norm(angle - change * tilt) / np.linalg.norm(angle)
        if np.linalg.norm(angle) > 1e-15
        else None
    )

    def phase_channel(v, ref):
        # Include every positive temporal bin on the propagating band.
        def adjoint(q):
            return (np.fft.ifft(base).conj() * np.fft.ifft(q)).imag[1:7]

        a = adjoint(ref)
        b = adjoint(v)
        slope = (a @ b) / (a @ a)
        ratio = (
            np.linalg.norm(b - slope * a) / np.linalg.norm(b)
            if np.linalg.norm(b) > 1e-16
            else None
        )
        return slope, ratio

    shift, ds = phase_channel(middle, -dt)
    bend, bs = phase_channel(angle, tilt)
    return dict(
        delay=tau,
        bearing=change,
        carrier_delay=phase,
        centroid=moment / direct,
        residual=shape,
        angle_residual=angular,
        phase_delay=shift,
        phase_bearing=bend,
        phase_delay_residual=ds,
        phase_bearing_residual=bs,
    )


def compare():
    active, diagonal, cal = exterior()
    data = []
    signals = {}

    def pair(p):
        return np.stack([p.real, p.imag], axis=-1).tolist()

    for direction in (1, -1):
        waves, base, dt, tilt, source = pilot(direction)
        for j, start in enumerate(g.TIMES):
            a = propagate(active[j], waves, direction)
            b = propagate(diagonal[j], waves, direction)
            q = b + cal["bias"] * a

            def result(s):
                return read(s, base, dt, tilt)

            u = diagonal[j] + cal["bias"] * active[j]
            flip = propagate(np.roll(u[:, ::-1], 3, axis=2), waves, direction)
            blocked = result(propagate(np.zeros_like(u), waves, direction))
            alt, ref, r_dt, r_tilt, _ = pilot(direction, carrier=1.2, spread=0.38)
            other = read(propagate(u, alt, direction), ref, r_dt, r_tilt)
            signals[str(start) + "_" + str(direction)] = pair(q)
            data.append(
                dict(
                    direction=direction,
                    start=start,
                    transparent=result(q),
                    blocked=blocked,
                    opposite_source=result(flip),
                    other_band=other,
                    positive=result(b + a),
                    negative=result(b - a),
                    dephased=result(b),
                    flat=result(
                        propagate(
                            np.broadcast_to(
                                (diagonal[j] + cal["bias"] * active[j])[
                                    :, WIDTH : WIDTH + 1
                                ],
                                active[j].shape,
                            ),
                            waves,
                            direction,
                        )
                    ),
                )
            )
    return dict(
        records=data,
        sender=pair(source),
        blank=pair(base),
        outgoing_derivatives=signals,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    data = compare()
    if parser.parse_args().verify:
        g.verify(data, json.loads((HERE / "traces.json").read_text()))
        print("Verified tagged wave comparison.")
    else:
        print(json.dumps(data, indent=2, allow_nan=False))
