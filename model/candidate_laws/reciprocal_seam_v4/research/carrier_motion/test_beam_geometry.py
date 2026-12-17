"""Independent two-path expansion of all reported frequencies."""

import json
from cmath import exp
from fractions import Fraction
from math import cos, hypot, pi, sin

import numpy as np

from model.candidate_laws.reciprocal_seam_v4.research.carrier_motion import (
    beam_geometry as b,
)

RAW = json.loads(b.RAW.read_bytes())["trials"]


def test_colours():
    eye = np.eye(27)
    x, y = [eye.reshape(3, 3, 3, 27).swapaxes(0, i).reshape(27, 27) for i in (1, 2)]
    a, h = [(eye + 1j * s) / (1 + 1j) for s in (x, y)]
    w = h @ a @ h
    basis = [(eye - s) / 2 - eye / 3 for s in (x, y, x @ y @ x)] + [
        -1j * (x @ y - y @ x) / 4,
        (eye / 9 - (x @ y + y @ x) / 2) / 2,
    ]
    for k, op in zip(
        b.SEAMS, [a.conj().T, h.conj().T @ a, a.conj().T @ h @ a], strict=True
    ):
        unit = b.colour(0, 0, 0, 0, 0)[k]
        calc = unit * eye + sum(
            (b.colour(*arg)[k] - unit) * s
            for arg, s in zip(np.eye(5), basis, strict=True)
        )
        assert np.max(abs(w.conj().T @ op @ w - calc)) < 1e-14


def sources():
    r = (2 - 1j) / 3
    central = {"blank": 0, "selected": 1 / 18, "remaining": -1 / 9}
    data = json.loads(b.SOURCE.with_name("matched_sources.json").read_bytes())
    for k, v in data["trials"].items():
        z = float(Fraction(v["high_minus_low"]["switch"][0])) / 2
        central[k + "+"] = z
        central[k + "-"] = -z
    for k, z in central.items():
        yield k, (r.conjugate(), 5 / 9 - z, r), z
    for k, r, c in [("S", 1, 1), ("A", -1j, 1), ("M", (1 - 1j) / 2, 1 / 4)]:
        yield k, (r.conjugate(), c, r), None
    for side, chi in [("+", 1 / 24), ("-", -1 / 24)]:
        yield "exchange" + side, tuple(b.colour(0, 0, 0, chi, 0).values()), None


def test_two_paths():
    e = 1 / 108
    g = pi / 4
    h = hypot(g, e / 2)
    scale = exp(-1j * (g + e / 2))
    a, v = [scale * (cos(h) + 1j * s * e * sin(h) / (2 * h)) for s in (1, -1)]
    t = 1j * scale * g * sin(h) / h
    p = abs(t) ** 2
    d = v.conjugate() * exp(-1j * e)
    ref = a.conjugate() ** 2 * t**2 / 3
    settings = 0
    for k, (x, y, z), u in sources():
        for key, dd in [("native", 0), ("positive", 1 / 216), ("negative", -1 / 216)]:
            if k not in RAW[key]:
                continue
            row = RAW[key][k]
            pred = {"single": p}
            for link, q, l, r, m in [
                ("short", 1, 1, 1, 1),
                ("VH", 1, 1, abs(a) ** 2, a * x * exp(-2j * e)),
                ("GH", p, abs(v) ** 2, abs(a) ** 2, a * d * y * exp(-2j * (e + dd))),
                ("GI", p**2, abs(v) ** 2, 1, d * z * exp(-2j * e)),
            ]:
                if link != "short":
                    pred["prefix" + link] = q
                for j in range(4):
                    pred[link + str(j)] = q * (
                        abs(a) ** 4 * l + p**2 * r + 2 * (ref * m * (2 + 1j**j)).real
                    )
            assert pred.keys() == row.keys()
            for name, expected in pred.items():
                settings += 1
                assert abs(expected - row[name][0]) < 7e-14, (
                    key,
                    k,
                    name,
                    expected,
                    row[name][0],
                )
                if key == "native" and u is not None:
                    mix = sum(
                        w * RAW[key][s][name][0]
                        for w, s in zip(
                            (
                                10 / 27 - 2 * u / 3,
                                16 / 27 + 4 * u / 3,
                                1 / 27 - 2 * u / 3,
                            ),
                            "SMA",
                            strict=True,
                        )
                    )
                    assert abs(mix - expected) < 7e-14
    assert settings == 440


def test_receipt():
    data = b.make()
    assert data == json.loads(b.RAW.with_name("beam_geometry.json").read_bytes())
    for name, arm in data["trials"]["native"].items():
        if not name.startswith("exchange"):
            assert abs(arm["ideal_phase"] + 1 / 54) < 1e-10
