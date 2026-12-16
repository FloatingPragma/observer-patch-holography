"""Independent light-cone, cancellation and charged edge checks."""

import json

import numpy as np
from flint import arb, ctx

from . import transfer_edge as t


def test_one_row_only():
    for field in (-1, 0):
        cells, sweep = t.guide(field)
        lower, upper = t.pair.gates(field)

        # Pull each terminal seat back through B then A, including both stays.
        def row(u):
            return np.r_[u[0, 1] * u[1], u[0, 0] * u[0]]

        expected = np.zeros((8, 8), complex)
        expected[:4, 4:] = np.outer(row(lower), row(upper))
        signed = np.array([expected[i] for i in cells])
        v = sweep[cells.index((2, 6))]
        # Ignore one phase per sweep, common to all placements.
        np.testing.assert_allclose(v, signed * np.vdot(signed, v), rtol=0, atol=2e-14)
        for line in (0, 1):
            # Unrestricted relative-line amplitude at the tested separation.
            assert abs(t.pair.lines(field, 0)[1][t.pair.R + 3, line]) > 0.1
            a, b = t.profiles(field, line, 1.4, 1.5)
            x, y = np.stack([a, a]), np.stack([b, -b])
            assert abs(np.vdot(x, y)) < 1e-13
            # Forget the relative phase. Location probabilities summed over
            # four uncontrolled phases have zero contrast for every command.
            packets = (x[..., None] + y[..., None] * t.pair.Z) / 2
            assert (
                np.max(abs(np.linalg.norm(packets.reshape(-1, 4), axis=0) - 1)) < 1e-13
            )
            amp = np.einsum("ij,ijz->z", expected[:4, 4:], packets[0])
            mixed = np.array([np.roll(abs(amp) ** 2, i) for i in range(4)]).mean(0)
            assert abs(mixed @ t.pair.Z) < 1e-14


def test_held_pitches_and_control():
    def check(x, y):
        if isinstance(x, dict):
            assert x.keys() == y.keys()
            for key in x:
                check(x[key], y[key])
        elif isinstance(x, list):
            for a, b in zip(x, y, strict=True):
                check(a, b)
        elif isinstance(x, float):
            assert abs(x - y) < 1e-10
        else:
            assert x == y

    data = t.report()
    check(data, json.loads(t.OUT.read_bytes()))
    assert abs(np.diff(data["detunings"])[0] - 6 * data["chi"]) < 1e-12
    for d, n in zip(data["panels"], (4, 4, 5, 4), strict=True):
        assert d["matched"]["n"] == n
        assert abs(d["matched"]["beat"]) < 1e-11
        assert abs(d["frequency"] - t.pair.lines(d["field"], 0)[0][d["line"]]) < 1e-11
        for row, step in zip(
            [*d["compared"], d["matched"], d["shifted_split_4"], d["base"]],
            (3, 4, 5, n, 4, 0),
            strict=True,
        ):
            assert row["contrast"] > 0.014
            assert abs(row["pitch_change"] - step / 18) < 1e-12
        for row in d["compared"]:
            assert abs(row["window"][1] - row["beat"]) < 1e-11
    first = data["panels"][0]
    assert first["compared"][1]["beat"] < -0.00065
    assert first["shifted_split_4"]["beat"] > 0.00198


def test_error_boxes():
    # Reconstruct directly from the two sharp rates and one measured phase.
    returns = json.loads(t.sharp_return.OUT.read_bytes())
    data = json.loads(t.OUT.read_bytes())
    with ctx.workprec(128):
        chi = arb(data["chi"], 7e-8)
        for d in data["panels"]:
            row = next(
                c
                for c in returns["tests"]
                if c["entry"] == 1235 and c["key"] == f"uniform_{d['field']}"
            )
            r, s = [arb(x, 1.01e-8) for x in row["rates"][1:4:2]]
            p = 1 - r.sqrt()
            a = (((1 - p**2) ** 2 - s) / (8 * p * (1 - p))).sqrt()
            assert 2 * (arb("1e-7") / arb(".014")).asin() < arb(".0000143")
            omega = (
                arb.pi()
                - a.acos()
                - (arb(1) / 2).acos()
                - arb(d["base"]["beat"], 1.5e-5)
            )
            for candidate in d["compared"]:
                n = candidate["n"]
                q = 6 * chi * n + arb(0, 1.5e-5)
                z = (q / 2).sin()
                h = ((p - 0.5) ** 2 + 2 * p * z**2).sqrt()
                lo = 2 * ((a + 0.5 - h) / 2).asin()
                hi = arb.pi() - (a - p * z).acos() - ((1 - z) / 2).acos()
                assert abs(hi - omega - arb(candidate["beat"], 1.5e-5)) < 5e-5
                if n < d["matched"]["n"]:
                    assert lo - omega > 0.008
                else:
                    assert hi - omega < -0.0006
