"""Compare admission tomography with three separate held terminal signs."""

import json
from fractions import Fraction as F
from functools import cache
from math import exp, sqrt

import numpy as np

from ..sky import sky
from .double import PARK, pair, spare
from .filters import certify, survey
from .interval import certificate

Q = 0.5
N = 1 << 26
EPS = 0.0004
SEED = 202612171312
TOL = 2e-12


def close(a, b):
    assert np.max(abs(np.asarray(a) - np.asarray(b))) < TOL


@cache
def native(word, start):
    # Read each helper on the success path only. The failure rows are disjoint.
    transfer = sky.ROOT[:, start : start + 2].copy()
    missed = []
    for c in word:
        if c in "hj":
            j = start + 2 + int(c == "j")
            missed.append(transfer[j].copy())
            transfer[j] = 0
        else:
            transfer = sky.pulses()[start + int(c)] @ transfer
    keep = transfer[start : start + 2].copy()
    transfer[start : start + 2] = 0
    close(transfer, 0)
    all_rows = np.vstack([keep, *missed])
    close(all_rows.conj().T @ all_rows, sky.EYE)
    return keep, np.array(missed).reshape(-1, 2)


@cache
def prepare(axis):
    # Use the actual single attempts from the sky preparation. No retries.
    word = {"Z": "", "Y": "0", "X": "01h0011100h"}[axis]
    gate, misses = native(word, 2)
    efficiency = 0.5 if axis == "X" else 1.0
    close(gate.conj().T @ gate, efficiency * sky.EYE)
    for i in range(2):
        v = sky.prepare(axis, 1 - 2 * i)[2:4]
        close(
            np.outer(gate[:, i], gate[:, i].conj()), efficiency * np.outer(v, v.conj())
        )
    return gate, misses, efficiency


def probs(rows, rho):
    return np.diag(rows @ rho @ rows.conj().T).real


def draws(rng, p):
    v = np.asarray(p)
    close(v.sum(), 1)
    assert v.min() > -TOL
    # Remove rounding at dark ports and put the large blank last in the sampler.
    v = np.where(v < 1e-14, 0, v)
    counts = rng.multinomial(N, np.roll(v / v.sum(), -1))
    return np.roll(counts, 1).tolist()


def calibration(code, rng):
    # Six admissions observed on AC. No terminal sign enters the fit.
    gate, losses = native(code, 2)
    readings = []
    for axis in "XYZ":
        launch, failures, _ = prepare(axis)
        for i in (0, 1):
            v = launch[:, i]
            lost = np.sum(abs(failures[:, i]) ** 2)
            p = [
                1 - Q,
                Q * lost,
                Q * np.sum(abs(losses @ v) ** 2),
                Q * np.sum(abs(gate @ v) ** 2),
            ]
            readings.append(draws(rng, p))
    return readings


def fit(readings):
    rates = np.array([row[-1] / N for row in readings]).reshape(3, 2)
    rates /= Q * np.array([0.5, 1, 1])[:, None]
    m = rates.mean()
    s = (rates[:, 0] - rates[:, 1]) / 2
    d = sqrt(m**2 - s @ s)
    return m, s, d


def prediction(m, s, d, u):
    intensity = m + s @ u
    signs = s + d * u + (s @ u) * s / (m + d)
    return Q * np.column_stack((intensity + signs, intensity - signs)) / 2


def held(code, account, axis, rng):
    # Separate matched copies. The receiver applies the same four-seat word
    # after routing. The only mark in the control is on the launch rail.
    gate, miss = native(code, 0)
    moved = sky.product(sky.ROUTE)[:2, 2:4]
    start, _, _ = prepare(axis)
    v = moved @ start
    rho = (v * [7 / 8, 1 / 8]) @ v.conj().T
    if account == "mark":
        rho = np.diag(np.diag(rho))
    block = gate @ rho @ gate.conj().T
    if account == "swap":
        p = sky.product((0, 0))[:2, :2]
        block = p @ block @ p.conj().T
    losses = Q * probs(miss, rho)
    answers = []
    for name in "XYZ":
        word, plus, minus = sky.analysis(0, name)
        weights = Q * probs(sky.product(word)[:, :2], block)
        p = [1 - Q, *losses, weights[plus].sum(), weights[minus].sum()]
        answers.append(draws(rng, p))
    return answers


def round_trip(f, rng):
    # AC filter, routing, opposite DB filter on the *same* signal.
    a, first = native(f.code, 2)
    b, last = native(f.back, 0)
    through = sky.product(sky.ROUTE)[:2, 2:4] @ a
    out = b @ through
    gain = float(f.gain) ** 2 / 16
    close(out, out[0, 0] * sky.EYE)
    close(abs(out[0, 0]) ** 2, gain)
    y, _, _ = prepare("Y")
    v = y[:, 0]
    word, plus, minus = sky.analysis(0, "Y")
    ports = abs(sky.product(word)[:, :2] @ out @ v) ** 2
    close(ports[plus].sum(), gain)
    close(ports[minus].sum(), 0)
    p = [
        1 - Q,
        Q * np.sum(abs(first @ v) ** 2),
        Q * np.sum(abs(last @ through @ v) ** 2),
        Q * ports[plus].sum(),
        Q * ports[minus].sum(),
    ]
    return draws(rng, p)


def combined(rows):
    return [[row[0], sum(row[1:-2]), *row[-2:]] for row in rows]


def one(f, rng):
    certify(f)
    for start in (0, 2):
        mat, _ = native(f.code, start)
        visits = sum(c.isdigit() for c in f.code)
        close(np.exp(1j * visits / 108) * mat, f.target)
    readings = calibration(f.code, rng)
    model = fit(readings)
    targets = {}
    for axis in "ZY":
        u = 0.75 * np.eye(3)["XYZ".index(axis)]
        theory = prediction(*model, u)
        measured = held(f.code, "live", axis, rng)
        err = np.max(abs(np.array([row[-2:] for row in measured]) / N - theory))
        assert err < 0.001
        targets[axis] = {
            "prediction": theory.round(9).tolist(),
            "observed": measured if axis == "Z" else combined(measured),
            "max_error": round(float(err), 10),
        }
    controls = {}
    if f.b == (1, 1, 0):
        for flag in ("mark", "swap"):
            controls[flag] = combined(held(f.code, flag, "Y", rng))
    return {
        "a": f.a,
        "b": f.b,
        "denominator": f.denominator,
        "word": f.code,
        "normal": [str(x) for x in f.normal],
        "d": str(f.gain),
        "budget_fraction": str(F(1, 32) / f.gain),
        "paired": pair(f),
        "admissions": readings,
        "held": targets,
        "controls": controls,
        "AC_DB_return": round_trip(f, rng),
    }


def run():
    source = sky.registration()
    rng = np.random.default_rng(SEED)
    banks = {
        name: [one(f, rng) for f in survey(gentle)]
        for name, gentle in (("OPH", False), ("gentle", True))
    }
    return {
        "source": source,
        "parking": PARK,
        "spare": spare(),
        "seed": SEED,
        "N": N,
        "q": Q,
        "epsilon": EPS,
        "family_failure_bound": 2 * 404 * exp(-2 * N * EPS**2),
        "bounds": {name: certificate(rows, N) for name, rows in banks.items()},
        "banks": banks,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
