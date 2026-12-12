"""Two disclosure orders of one four-flag experiment at observer 0."""

from hashlib import sha256
from itertools import product
import json
from math import sin
from pathlib import Path

import numpy as np
import sympy as sp

from ....record_ball.recovery.vacuum.ray.transfer.ground.step import read as step

HERE = Path(__file__).resolve().parent
ball = step.ball
# A and D are the extremal signs. M, O, B, C form the repeated steps.
# I and K project via the line F,G,H,D.
LINES = ("CBOMA", "MOBCD", "IKA", "FGHD", "IFM", "IGO", "IHB", "KFO", "KGB", "KHC")
ORDERS = ("13", "31", "1324", "1234")
FLAGS = "1234"


def marks(x):
    """Use an exact x in (0,1)."""

    def w(z):
        return 3 * z / (4 - z), (1 - z) / (2 * (4 - z))

    return {
        "A": (-1, 0),
        "M": (-x, 0),
        "O": (0, 0),
        "B": (x, 0),
        "C": (2 * x / (1 + x * x), 0),
        "D": (1, 0),
        "I": (0, sp.Rational(1, 2)),
        "K": (-3 * x / (1 + 4 * x), (1 + x) / (2 * (1 + 4 * x))),
        "F": w(-x),
        "G": w(sp.Integer(0)),
        "H": w(x),
    }


def operators(colour, h, correct=True):
    """Probe colours indexed 0,1. Copy a flag before undoing a detected swap."""
    u = ball.exchange(h).reshape(2, 2, 2, 2)
    keep = u[:, colour, :, colour]
    fail = u[:, 1 - colour, :, colour]
    if correct:
        swap = ball.swap().reshape(2, 2, 2, 2)
        fail = swap[:, colour, :, 1 - colour] @ fail
    np.testing.assert_allclose(
        keep.conj().T @ keep + fail.conj().T @ fail, ball.IDENTITY, atol=1e-14, rtol=0
    )
    return keep, fail


def archive(h, correct=True):
    """Sum by named failed probes, not order of disclosure. Do not stop at first loss."""
    g = step.rec.START @ step.frame()
    probes = [operators(colour, h, correct) for colour in (0, 0, 1, 1)]
    rows = {}
    for bits in product((0, 1), repeat=4):
        v = g
        for i, bit in enumerate(bits):
            v = v @ probes[i][bit].T
        failed = "".join(k for k, b in zip(FLAGS, bits, strict=True) if b)
        rows[failed] = ball.marginal(v)
    np.testing.assert_allclose(
        sum(rows.values()), ball.IDENTITY / 2, rtol=0, atol=1e-14
    )
    return rows


def selected(rows, word):
    return sum(a for lost, a in rows.items() if set(word).isdisjoint(lost))


def frequency(x):
    return float(format(float(x), ".12g"))


def contractions(rows, h):
    r = 1 - sin(h / 2) ** 2
    check = step.mark(h)
    traces = {}
    # All 16 subsets. Every extension must remove the right home ray.
    for bits in product((0, 1), repeat=4):
        key = "".join(k for k, b in zip(FLAGS, bits, strict=True) if b)
        m, n = sum(bits[:2]), sum(bits[2:])
        expected = ((r**n + r**m) * ball.IDENTITY + (r**n - r**m) * ball.X) / 4
        cur = selected(rows, key)
        np.testing.assert_allclose(cur, expected, rtol=0, atol=2e-14)
        traces[key] = weight = cur.trace().real
        if key == "1":
            assert abs(weight - check["forward"]) < 1e-14
            assert abs(step.rec.signs(cur / weight)[0] - check["x"]) < 1e-14
        for k in set(FLAGS) - set(key):
            axis = -ball.X if k in "12" else ball.X
            lost = cur - selected(rows, key + k)
            ray = lost.trace().real * (ball.IDENTITY + axis) / 2
            np.testing.assert_allclose(lost, ray, rtol=0, atol=2e-14)
    # IDs of retained trials coincide at return, including in finite samples.
    order = {}
    for word in ORDERS:
        keys = ["".join(sorted(word[:j])) for j in range(len(word) + 1)]
        order[word] = [frequency(traces[k]) for k in keys]
        assert abs(traces[keys[-1]] - r ** (len(word) // 2)) < 1e-14
    return order


def read():
    src = step.scale.HERE / "record.json"
    parent = json.loads(src.read_bytes())
    survey = ball.path(None)
    assert survey["manifests"][parent["run"]] == parent["manifest"]
    assert survey["release"] == parent["release"]
    data = []
    for obs in parent["stations"]:
        h = step.command(obs["rates"])["direct"]
        assert float(step.scale.ANGLE) < h < 1
        rows = archive(h)
        p = sin(h / 2) ** 2
        x = p / (2 - p)
        rates = {}
        for key, home in rows.items():
            vals = []
            for sign, indices in ((1, "34"), (-1, "12")):
                ideal = (
                    (1 - p) ** (2 - len(key)) * p ** len(key) / 2
                    if set(key) <= set(indices)
                    else 0
                )
                assert (
                    abs(
                        np.trace((ball.IDENTITY + sign * ball.X) @ home).real / 2
                        - ideal
                    )
                    < 1e-14
                )
                vals.append(frequency(ideal))
            rates[key or "none"] = vals
        data.append(
            dict(
                edge=obs["edge"],
                owner=obs["owner"],
                h=h,
                x=frequency(x),
                second=frequency(2 * x / (1 + x * x)),
                forward=frequency(1 - p / 2),
                reverse=frequency((1 - p) / (1 - p / 2)),
                by_failed_flags_plus_minus=rates,
                kept_per_start=contractions(rows, h),
                uncorrected_missing_weight=frequency(p**2 * (2 - p) / 2),
                half_scale_gap_in_radial_tanh=frequency(
                    3 * x**3 / ((1 + x * x) * (4 + x * x))
                ),
            )
        )
    return dict(
        release=survey["release"],
        manifests=survey["manifests"],
        sites=survey["sites"],
        ports=survey["ports"],
        input_sha256=sha256(src.read_bytes()).hexdigest(),
        absolute_phase_error=str(step.scale.ANGLE),
        lines=list(LINES),
        stations=data,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
