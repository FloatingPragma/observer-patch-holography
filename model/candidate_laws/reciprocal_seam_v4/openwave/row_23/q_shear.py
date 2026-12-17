"""Separate the two shears on the Q split proposal with one terminal electric meter."""

import json
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import pi
from pathlib import Path

from . import q_exposure as q

OUT = Path(__file__).with_suffix(".json")
# Q circulation, reverse face-10 circulation, electric phase on M to 10.
SETTINGS = tuple((c, d, c * d) for c, d in product((1, -1), repeat=2))
HELD = (1, 1, -1)


def shift(g, c, d, u):
    """Shift of direct, magnetic and induced terms. No AB price change."""
    e = defaultdict(F)
    for face, turn in ((12, c), (10, -d)):
        for dart in g.boundary[face]:
            q.fb.add(e, dart, F(turn))
    assert not e[q.AB]
    z = [F()] * len(g.area)
    for dart, sign in ((q.READ, -1), (q.READ[::-1], 1)):
        f = g.index[dart]
        z[f] += F(sign * u) / g.area[f]
    direct, flux = e[q.READ], z[3] - z[10]
    after = q.fb.step(g, (e, z))[0][q.READ]
    return direct, flux, after - direct - flux


def recover(raw):
    """Invert only the four sharp-copy means."""
    pairs = tuple(zip(SETTINGS, raw, strict=True))
    base = sum(raw) / 4
    c, d, p = (sum(x[i] * m for x, m in pairs) / 4 for i in range(3))
    gain = d + 13 * c / 2
    if not gain or not p:
        raise ValueError("Unresolved electric gain or magnetic response")
    return {
        "C": c,
        "D": d,
        "P": p,
        "gain": gain,
        "electric": -27 * c / (2 * p),
        "magnetic": -2 * p / (3 * gain),
        "prediction": base + c + d - p,
    }


def trial(
    g, case, *, electric=1, magnetic=1, turn=pi / 4, gain=1, bias=0, phase_scale=1
):
    word, drive, jump, x, parts, column, _ = case
    hop, dwell = q.populations(x, jump, turn, electric=electric)

    def answer(signs, index):
        c, d, u = signs
        direct, flux, induced = (
            float(v + w)
            for v, w in zip(parts, shift(g, c, d, u * phase_scale), strict=True)
        )
        live = jump * float(column) * float(dwell[index])
        return bias + gain * (direct + magnetic * (flux + electric * (induced + live)))

    sharp = [answer(signs, 0) for signs in SETTINGS]
    phase = [answer((0, 0, 0), i) for i in (1, 2)]
    inferred = recover(sharp)
    inferred["exchange"] = float(
        q.infer(jump, hop[0], (phase[0] - phase[1]) / 2, inferred["C"])
    )
    return {
        "word": word,
        "drive": drive,
        "sharp": sharp,
        "held": answer(HELD, 0),
        "phase": phase,
        "hop": float(hop[0]),
        "inferred": inferred,
    }


def bounds(eps=F(1, 100000)):
    """At unit shear scales and gain, from errors on each raw mean."""
    # The dominant c weight fixes the sign of every error coefficient.
    kerr = 13 * eps / 2
    return {
        "gain": kerr,
        "magnetic": kerr / (1 - kerr),
        "electric": 9 * eps,
        "held_residual": 3 * eps,
    }


def report():
    g = q.strip.q.apparatus()[0].chart
    cases = list(q.incident())
    return {
        "manifest": q.strip.MANIFEST,
        "scope": "Proposed AB split visit. Supplied electric width three.",
        "settings": [list(s) for s in SETTINGS],
        "held": list(HELD),
        "nominal": [trial(g, x) for x in cases],
        "same_product_AD": [
            trial(g, cases[1], electric=a, magnetic=b, turn=pi / 8)
            for a, b in ((0.5, 0.5), (1, 0.25))
        ],
        "unit_error_limits_at_1e-5": {k: str(v) for k, v in bounds().items()},
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
