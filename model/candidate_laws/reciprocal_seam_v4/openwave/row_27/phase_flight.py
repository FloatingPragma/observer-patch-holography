"""Local impulse, single marked appointment and home readout on a priority guide."""

import json
from math import acos, asin, pi, sqrt
from pathlib import Path

import numpy as np
from numpy.polynomial import Polynomial

from ..rest_reference import step
from ..row_26 import priority_echo as echo

OUT = Path(__file__).with_suffix(".json")
HOME = 96
WINDOW = 95
STATIONS = HOME + 2 * np.arange(4)
PITCHES = (0.1, 0.4, 1.25, 2.2, 2.9, 1.8)
ATTENUATION = 1.6


def release():
    """Use zero path flux and one positive single on every active holder."""
    import networkx as nx

    with np.load(step.s.RUNS / "level4-seed2026120113.npz") as f:
        ports, _ = step.s.native_inputs(f["neighbors"], f["reverse"], f["primary_rows"])
    outside = nx.Graph((i, int(j)) for i, ps in enumerate(ports) for _, j in ps)
    outside.remove_edges_from(step.pairwise(step.SITES))
    held = {}
    for comp in nx.connected_components(outside):
        active = comp.intersection(step.SITES)
        count = len(active)
        if not count:
            continue
        lower = (count + 2) // 3
        stock = [5] * lower + [1] * (3 * lower - count)
        rest = sorted(comp - active)
        assert len(rest) >= len(stock)
        held.update(zip(rest, stock))
    return {
        "lower": list(held.values()).count(5),
        "positive": list(held.values()).count(1),
    }


def calibration():
    """Measured X,Y plus probabilities at six holders, two single-site sends."""
    v = np.eye(step.N, dtype=complex)[:, HOME : HOME + 2]
    data = []
    for phase in (0, 1):
        pairs = v[phase : step.N - phase].reshape(-1, 2, 2)
        pairs[:] = (1 - 1j) / 2 * pairs + (1 + 1j) / 2 * pairs[:, ::-1]
        data.append(np.stack((v.real, v.imag), axis=-1)[HOME - 2 : HOME + 4] / 2 + 0.5)
    return np.array(data)


def branch(raw, k):
    turns = (2 * raw[..., 0] - 1) + 1j * (2 * raw[..., 1] - 1)
    half = turns[0, 2:4]
    spatial = np.exp(-1j * (pi + k) * np.arange(-1, 2))
    symbol = 1j * np.einsum("a,aij->ij", spatial, turns[1].reshape(3, 2, 2))
    omega = acos(float(np.trace(symbol).real) / 2)
    mode = np.linalg.eigh((symbol.conj().T - symbol) / (2j))[1][:, -1]
    current = abs((symbol @ mode)[0]) ** 2 - abs((half @ mode)[0]) ** 2
    return omega, float(current)


def impulse(shutter=False):
    """Amplitudes from each possible start on the agreeing cuts, all paths."""
    v = np.eye(step.N, dtype=complex)[:, STATIONS]
    coefficients = []
    for t in range(WINDOW + 1):
        coefficients.append(v[STATIONS].copy())
        for phase in (0, 1):
            pairs = v[phase : step.N - phase].reshape(-1, 2, len(STATIONS))
            pairs[:] = (1 - 1j) / 2 * pairs + (1 + 1j) / 2 * pairs[:, ::-1]
        if shutter:
            v[HOME + 3] *= -1
    return np.array(coefficients)


def records(shutter=False):
    """Home X, Y positive rates at each stop, with the mark time averaged."""
    a = impulse(shutter)
    n = np.arange(WINDOW + 1)
    e = np.array(
        [np.convolve(a[:, 0, j], a[:, j, 0])[: len(n)] / (n + 1) for j in range(1, 4)]
    )
    v = a[:, 0, 0]
    minus = v - 2 * e
    return (
        np.stack(
            [
                np.broadcast_to(v, e.shape).real,
                np.broadcast_to(v, e.shape).imag,
                minus.real,
                minus.imag,
            ],
            axis=-1,
        )
        / 2
        + 0.5
    )


def taps(p):
    n = np.arange(p.shape[1])
    return ((p[:, :, 0] - p[:, :, 2]) + 1j * (p[:, :, 1] - p[:, :, 3])) * (
        1j**n * (n + 1)
    )


def window(k):
    lam = np.exp(-ATTENUATION + 1j * k)
    return min(np.roots([1, -1 - (lam + 1 / lam) / 2, 1]), key=abs)


def real_branch():
    """Map temporal coefficients h1..h7 to spatial powers lambda^0..lambda^6."""
    w = Polynomial([0, 1])
    z = Polynomial([0])
    for _ in range(7):
        z = (2 * w * (1 - z + z * z) - w * w * z).cutdeg(6)
    series = [(2 * (1 + z * z) * z**n).cutdeg(6) for n in range(7)]
    return np.array([np.pad(f.coef, (0, 7 - len(f.coef))) for f in series])


def unwrap(z, target):
    return float(np.angle(z) + 2 * pi * round((target - np.angle(z)) / (2 * pi)))


def bands(p, changed, local):
    h = taps(p)
    alt = taps(changed)
    coeff = h[:, 1:8] @ real_branch()
    length = 0.0
    out = []
    for k in PITCHES:
        omega, speed = branch(local, k)
        z = window(k)
        r = abs(z)
        delay = z ** np.arange(WINDOW + 1)
        e = h @ delay
        alt_e = alt @ delay
        stop = WINDOW + 1
        tail = r**stop * (1 + stop * (1 - r)) / (1 - r) ** 2
        scale = 4 * sqrt(2) / (1 - r) ** 2
        err = tail + scale * 1e-10
        phase = unwrap(e[2] / e[0], 0 if not out else 2 * k * length)
        if not out:
            length = phase / (2 * k)
        cont = coeff @ np.exp(1j * k * np.arange(7))
        out.append(
            dict(
                k=k,
                omega=omega,
                speed=speed,
                discount=r,
                temporal_phase=float(np.angle(z)),
                amplitudes=np.column_stack([e.real, e.imag]).tolist(),
                near_phase=unwrap(e[1] / e[0], pi),
                S=phase,
                tail=tail,
                truncation_angle=sum(asin(tail / abs(e[j])) for j in [0, 2]),
                angle_at_1e10=sum(asin(err / abs(e[j])) for j in [0, 2]),
                control=unwrap(alt_e[2] / alt_e[0], 4 * k) - 4 * k,
                lossless=unwrap(cont[2] / cont[0], phase),
            )
        )
    return out


def report():
    wire = step.wire()
    c = json.loads(echo.OUT.read_text())["with_departures"]
    offsets = np.array(c["offset_twice"])
    waits = np.array(c["length_twice"])
    starts = (31 - offsets) // 2
    p = records()
    local = calibration()
    return dict(
        manifest=wire["manifest_sha256"],
        archive=wire["archive_sha256"],
        phase_placement="after complete staggered sweeps",
        held=release(),
        holders=np.array(step.SITES)[STATIONS].tolist(),
        starts=starts[STATIONS].tolist(),
        relay=((waits[STATIONS] - waits[HOME]) / 2).tolist(),
        local=local.tolist(),
        first_eight=p[:, :8].tolist(),
        bands=bands(p, records(True), local),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
