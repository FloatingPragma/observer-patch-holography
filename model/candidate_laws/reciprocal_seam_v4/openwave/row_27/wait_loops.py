"""A three-visit return that estimates a relative phase on the waiting colour."""

from hashlib import sha256
import json
from math import atan2, cos, pi, sin
from pathlib import Path

import numpy as np

from . import clock_closure as cc, paired_tags as tags
from ..row_26 import edge_calibration as edge

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**11
ALPHA = pi / 6
SIGNS = (1, -1)
PROBE = (0, 1, -1)
P = tags.P
Q = (1 + tags.Z) / 2


def pack(x):
    return np.rint(np.asarray(x) * UNIT).astype(np.int64).tolist()


def interpolate(r):
    a, w, m, e = r
    return 2 * a - 4 / 3, w + m - e - 2 / 3


def calibration(rho, a):
    # No signed launches. Only 290 measures, across A or across B.
    src = cc.source
    swap = src.o.swaps(3)(0, 1)
    half = (np.eye(243) + 1j * swap) / (1 + 1j)
    after = a @ rho @ a.conj().T
    marked = (after + swap @ after @ swap) / 2
    booked = half @ after @ half.conj().T
    right, left = src.repeat_effect(True), src.repeat_effect(False)
    return np.array(
        [np.vdot(right, src.o.region(rho, 0, 2)).real]
        + [np.vdot(left, src.o.region(x, 1, 2)).real for x in (after, marked, booked)]
    )


def rotate(rho, angle):
    v = np.exp(1j * angle * Q)
    return v[:, None] * rho * v.conj()


def propagate(rho, layers, extra=0):
    a, b = layers
    final = a.conj().T @ (P[:, None] * a)
    signed, hits = [], []
    for sign in SIGNS:
        # Synchronized frame with the transported native ray as first basis ray.
        at_one = tags.send(rho, sign, a)
        signed.append(Q @ at_one.diagonal().real)
        at_two = b @ rotate(at_one, extra) @ b.conj().T
        hits.append([np.vdot(final, rotate(at_two, j * ALPHA)).real for j in PROBE])
    return np.array(signed), np.array(hits)


def quadratures(rates, echo):
    f, b = interpolate(rates)
    r, plus, minus = echo[1] - echo[0]
    return r - f / 4 + b / 2, minus - plus


def read():
    src = cc.source
    raw = cc.OUT.read_bytes()
    deposit = json.loads(raw)
    assert deposit["chart"] == src.shared_relays.preparation(4)
    states, layers = src.inputs()
    states["full_triple"] = edge.reference(2 * src.o.patch.prepare()[0] / 7, layers)[0]
    states["blank"] = np.eye(243) / 243
    rows = {}
    for name in ("reference", "one_percent", "uniform", "full_triple", "blank"):
        rho = states[name]
        rates = calibration(rho, layers[0])
        f, b = interpolate(rates)
        if name in deposit["records"]:
            expected = np.array(deposit["records"][name]["repeat"]) / cc.UNIT
            assert abs(rates[:2] - expected[1:]).max() < 1e-10
        direct, echo = propagate(rho, layers)
        _, shifted = propagate(rho, layers, ALPHA)
        assert abs(direct[1] - direct[0] - f) < 1e-12
        for table, extra in ((echo, 0), (shifted, ALPHA)):
            for j, k in enumerate(PROBE):
                want = f / 4 + b * (cos(extra + k * ALPHA) - 0.5)
                assert abs(table[1, j] - table[0, j] - want) < 1e-12
            x, y = quadratures(rates, table)
            assert abs(x - b * cos(extra)) + abs(y - b * sin(extra)) < 1e-12
        rows[name] = dict(
            repeats=pack(rates),
            direct=pack(direct),
            returned=pack(echo),
            extra_pulse=pack(shifted),
            cosine_gain=pack(b),
            phase=pack(atan2(*quadratures(rates, echo)[::-1])) if b > 1e-4 else None,
        )
    return dict(
        unit=UNIT,
        timing_sha256=sha256(raw).hexdigest(),
        full_triple_sha256=sha256(edge.OUT.read_bytes()).hexdigest(),
        chart=deposit["chart"],
        source=290,
        waiting=291,
        launch_signs=list(SIGNS),
        scan_signs=list(PROBE),
        trials=rows,
        proper_wait=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
