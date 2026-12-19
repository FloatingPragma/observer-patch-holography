"""Compute the incoming wave from the layout, opening loads and comparisons."""

import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import spherical_jn

from ...chime import ports, sphere
from ...unison_loom import connection, relativity as kg
from .. import clock_trial, trial_booking
from ..wall_balance import power

HERE = Path(__file__).parent
SAMPLE = "7acbfc8cd7d9f23f029f1b62b16a40ad3b5ce2ba9ec8ccf1173a421320dcc657"
SEALS = "dd5c4382067795a2fde02ccbf592450cee8d048e57792ac8d3c98f0ae160e224"
LAYOUT = ("level", "faces", "partners", "neighbors", "ballots", "initial_loads")


def receipts():
    for panel in power.PINS:
        for key, info, tape, *_ in power.receipts(panel):
            yield panel, key, info, tape
    base = HERE / "sample"
    if trial_booking.digest(base / "arrivals.json") != SEALS:
        raise ValueError("different seals")
    seals = json.loads((base / "arrivals.json").read_bytes())
    for j, (key, row) in enumerate(power.manifest(base, SAMPLE).items()):
        info, tape, _ = clock_trial.read(base, key, row)
        if (
            len(seals[key]["seals"]) != 320
            or seals[key]["active"] != row["receipts"][0]["active_sha256"]
        ):
            raise ValueError("wrong active records")
        yield "new_any" if j < 4 else "new_neutral", key, info, tape


def scales(inst):
    model = power.calibration(inst)["model"]
    beta, speed = model["beta"], model["speed"]
    result = []
    for ell, q in enumerate(model["roots"][:2], 1):
        phase = speed * q
        k = np.sqrt(2 - 2 * np.cos(phase)) / kg.H
        B = k * np.sqrt(phase / np.sin(phase))

        def density(r):
            return (r * spherical_jn(ell, q * r)) ** 2

        radial_norm = quad(density, 0, 1)[0]
        W = quad(lambda r: (1 - r * r) * density(r), 0, 1)[0] / radial_norm
        S = spherical_jn(ell, q) ** 2 / radial_norm
        result.extend([[ell, q, k, B, radial_norm, W, S]] * (2 * ell + 1))
    return speed, beta, np.array(result).T


def compare(m, loads, contrast):
    """Reconstruct each contact in latest legal layers from the two reports."""
    if np.any(contrast == 0):
        raise ValueError("undecided comparison")
    code = np.zeros((m.n, 3), int)
    gain = np.zeros(len(contrast))
    for e in m.visits:
        i, j = m.pair[e].T
        a, b = loads[i], loads[j]
        total = a + b
        x = total // 2 + (total % 2) * (contrast[e] > 0)
        y = total - x
        left, right = m.slot[e].T
        code[i, left] = 27 * a + 9 * b + 3 * x + y
        code[j, right] = 27 * b + 9 * a + 3 * y + x
        gain[e] = x - a
        loads[i], loads[j] = x, y
    return code, gain


def drive(layout, differences, *, record_cost=None, next_loop=None):
    """No stop, sign, service history or reserved channel enters this function."""
    if set(layout) != set(LAYOUT):
        raise ValueError("supply only the public preparation")
    m = kg.layout(layout)
    mesh = connection.Mesh(layout)
    np.testing.assert_array_equal(m.pair, mesh.ends)
    inst = kg.instrument(layout)
    P, V = inst["P"][:, :8], inst["V"][:, :8]
    loads = np.array(layout["initial_loads"], int)
    z = np.sqrt(kg.S) * differences[0] / 2
    a = np.expm1(1j * z)[:, None, None]
    link = np.eye(5) + a * ports.P[m.port] + a.conj() * ports.Q[m.port]
    electric = np.zeros_like(link)
    phase = z.copy()
    journal, j, correction = [], [], []
    for contrast in differences:
        code, gain = compare(m, loads, contrast)
        journal.append(code)
        j.append(gain @ P)
        loops, gradient = mesh.evaluate(link)
        values = connection.channels(loops)
        if record_cost is not None:
            record_cost(gain, electric, values, gradient)
        magnetic = ((2 * values[:, 1] - 3 * values[:, 3]) / 5) * inst["sgn"]
        correction.append((magnetic - phase @ inst["C"]) @ V)
        link, electric = mesh.step(link, electric, gain, gradient)
        phase += kg.H * connection.central(electric)
    if next_loop is not None:
        # The following opening's loop is determined before its comparison.
        values = connection.channels(mesh.loops(link))
        next_loop(((2 * values[:, 1] - 3 * values[:, 3]) / 5 * inst["sgn"]) @ V)
    return inst, np.stack(journal, axis=1), z @ P, np.array(j), np.array(correction)


def checked(info, tape):
    settings = {k: info[k] for k in LAYOUT}
    inst, journal, x0, j, m = drive(settings, tape["lo"] - tape["hi"])
    np.testing.assert_array_equal(journal, sphere._codes(info).reshape(journal.shape))
    return inst, x0, j, m


def cuts(cal, x0, j, m, mode="driven"):
    """Coefficients of the regular wave at each cut. U is a wall-time derivative."""
    v, _, (_, q, k, B, *_) = cal
    h = kg.H
    Q = np.zeros(8)
    U = -h * B * x0 / v
    start = U.copy()
    if mode == "no_m":
        m = np.zeros_like(m)
    c, s = np.cos(q * v), np.sin(q * v)
    prediction, values, rates = [], [], []
    for gain, correction in zip(j, m, strict=True):
        P = B * Q
        G = k * (h * P / 2 - v * U / (h * B)) + correction
        impulse = gain - h * k * correction if mode != "closed" else 0
        Q = Q + impulse / B
        U = U + B * h * h * impulse / (2 * v)
        Q, U = c * Q + s * U / q, c * U - s * q * Q
        prediction.append([P, G, B * Q])
        values.append(Q)
        rates.append(U)
    return np.array(prediction), np.array(values), np.array(rates), start
