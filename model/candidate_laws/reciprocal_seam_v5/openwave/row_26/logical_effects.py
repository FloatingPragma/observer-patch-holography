"""A route-blind comparison for coherent letters on fork 204."""

import json
from pathlib import Path

import numpy as np

from . import untagged as u

echo = u.echo
path = echo.path
OUT = Path(__file__).with_suffix(".json")
SEED = 202612171456
N = 1 << 26
EPS = 0.0004
P = np.diag([1, 1, 0])
TURN = np.array([[1, 1, 0], [1, -1, 0], [0, 0, np.sqrt(2)]]) / np.sqrt(2)


def deliveries():
    """Map the original d,b,z inputs to the completed controls."""
    code = echo.basis(echo.COMPLEMENT)
    result = []
    for name in u.ROUTES:
        word = echo.packed(u.radii.BALANCED[name])
        _, ready = echo.budget(word, code)
        cost, sent = echo.budget([echo.LEFT, echo.RIGHT], ready)
        echo.d.close(cost, 2 * P)
        result.append(sent)
    return np.array(result)


def coherent_inputs():
    """Three supplied launches. Ignore global phases separately on each copy."""
    prep = path.walk(path.move(0, 1) + path.phase(1))
    active = prep @ path.prepare(3)
    blank = path.walk(path.move(1, 2) * 2) @ echo.d.idle()
    mixed = prep @ echo.strip(echo.coherent((0, 1)))[:, 0]
    code = echo.basis(echo.COMPLEMENT)
    out = []
    for state in (active, blank, mixed):
        w = code.conj().T @ state
        echo.d.close(code @ w, state)
        out.append(np.outer(w, w.conj()))
    return out


def meters():
    # Each question on a separate complete bank. All misses count as zero.
    banks = [echo.d.branches(i) for i in range(4)]
    return np.array([banks[0][1], banks[1][1], sum(x[2] for x in banks) / 4])


def slopes(difference):
    d, a, odd = np.asarray(difference) / (2 * u.e.H)
    return np.array([2 * (d - a), -4 * d]), 4 * odd


def report():
    opening = echo.d.check()
    spec, weights, _ = u.tickets()
    for key in ("manifest", "extract"):
        assert opening[key] == spec[key]
    routes = deliveries()
    active, blank, mixed = coherent_inputs()
    effects = meters()
    rng = np.random.default_rng(SEED)
    records = {}
    for mode in ("load", "transfer"):
        counts = []
        for sign in (-1, 1):
            rho = np.zeros((8, 8), complex)
            for v, p in zip(routes, u.e.changes(sign, mode == "transfer"), strict=True):
                assert p in (7 / 16, 9 / 16)
                arm = (7 * mixed + (active if p > 0.5 else blank)) / 8
                rho += v @ arm @ v.conj().T / 2
            probs = np.trace(effects @ rho, axis1=-2, axis2=-1).real
            exact = np.rint(128 * probs) / 128
            echo.d.close(probs, exact)
            counts.append(rng.binomial(N, exact).tolist())
        parts, check = slopes((np.array(counts[1]) - counts[0]) / N)
        records[mode] = {
            "DB_AC_odd": counts,
            "active_slopes": parts.tolist(),
            "odd_check": float(check),
            "aperture_slopes": (weights @ parts / u.e.DEN).tolist(),
        }
    return {
        "manifest": opening["manifest"],
        "extract": opening["extract"],
        "calibration_sha256": u.PIN,
        "seed": SEED,
        "bank_size": N,
        "radius": EPS,
        "tickets_24": weights.tolist(),
        "records": records,
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
